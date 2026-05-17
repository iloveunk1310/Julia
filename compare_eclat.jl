# Compare ECLAT across 4 modes:
#   1) default (lexicographic)
#   2) ascending-by-support
#   3) pruning only
#   4) ascending + pruning
#
# Usage:
#   julia compare_eclat.jl <spmf_file> <a> <b> <step>
#
#   a, b, step — min_sup as percentage of transactions in (0,100];
#                sweep from min(a,b) to max(a,b), stepping by step (last point ≤ hi).
#
# Example:
#   julia compare_eclat.jl transactions.txt 10 50 5
#
# Outputs (same folder as this script):
#   - compare_eclat_results.csv — time + allocated bytes (from @timed) per run
#   - compare_eclat.png       — if package Plots is installed (otherwise CSV only)
#

const ECLAT_SRC = joinpath(@__DIR__, "eclat.jl")
include(ECLAT_SRC)

# Load Plots once
const PLOTS_MOD = try
    import Plots
    Plots
catch
    nothing
end

function min_sup_count_from_pct(pct::Float64, n_tids::Int)::Int
    return max(1, ceil(Int, (pct / 100) * n_tids))
end

function sweep_percent_range(a::Float64, b::Float64, step::Float64)::Vector{Float64}
    if step <= 0
        error("step must be positive")
    end
    if !(0 < a <= 100 && 0 < b <= 100)
        error("a and b must be in (0, 100]")
    end
    lo, hi = min(a, b), max(a, b)
    return collect(range(lo, hi; step = step))
end

"""Time (s) and allocated memory (MiB) for one `run_eclat` call, via `@timed`."""
function benchmark_run(
    transactions,
    tidlst,
    min_sup::Int,
    improve::Bool,
    improve_prune::Bool,
)::NamedTuple{(:time_s, :alloc_mb, :frequent), Tuple{Float64, Float64, OrderedDict{Vector{Int}, Int}}}
    GC.gc(true)
    r = @timed run_eclat(transactions, tidlst, min_sup, improve, improve_prune)
    time_s = r.time
    alloc_mb = r.bytes / 1024^2
    frequent = r.value
    return (; time_s, alloc_mb, frequent)
end

function canonicalize_frequent(
    frequent::OrderedDict{Vector{Int}, Int},
)::Dict{Tuple{Vararg{Int}}, Int}
    canon = Dict{Tuple{Vararg{Int}}, Int}()
    for (itemset, sup) in frequent
        canon[Tuple(sort(itemset))] = sup
    end
    return canon
end

function assert_same_frequent(
    f1::OrderedDict{Vector{Int}, Int},
    f2::OrderedDict{Vector{Int}, Int},
    label1::AbstractString,
    label2::AbstractString,
    pct::Float64,
    min_sup_count::Int,
)
    d1 = canonicalize_frequent(f1)
    d2 = canonicalize_frequent(f2)
    if d1 == d2
        return
    end

    only_default = setdiff(Set(keys(d1)), Set(keys(d2)))
    only_asc = setdiff(Set(keys(d2)), Set(keys(d1)))
    common = intersect(Set(keys(d1)), Set(keys(d2)))
    support_mismatch = [k for k in common if d1[k] != d2[k]]

    msg = "Frequent itemsets mismatch at min_sup=$(round(pct, digits=4))% (count=$min_sup_count), " *
          "between '$label1' and '$label2'. " *
          "only_$label1=$(length(only_default)), only_$label2=$(length(only_asc)), support_mismatch=$(length(support_mismatch))."
    error(msg)
end

function write_results_csv(
    out_path::AbstractString,
    percents,
    t_default,
    t_ascend,
    t_prune,
    t_both,
    alloc_default,
    alloc_ascend,
    alloc_prune,
    alloc_both,
)
    open(out_path, "w") do io
        println(
            io,
            "min_sup_pct,time_s_default,time_s_ascending,time_s_prune,time_s_ascending_prune,alloc_mib_default,alloc_mib_ascending,alloc_mib_prune,alloc_mib_ascending_prune",
        )
        for k in eachindex(percents)
            println(
                io,
                "$(percents[k]),$(t_default[k]),$(t_ascend[k]),$(t_prune[k]),$(t_both[k]),$(alloc_default[k]),$(alloc_ascend[k]),$(alloc_prune[k]),$(alloc_both[k])",
            )
        end
    end
end

function try_save_plots(
    percents,
    t_default,
    t_ascend,
    t_prune,
    t_both,
    alloc_default,
    alloc_ascend,
    alloc_prune,
    alloc_both,
    out_png::AbstractString,
)::Bool
    Plt = PLOTS_MOD
    Plt === nothing && return false
    p_time = Plt.plot(
        percents,
        hcat(t_default, t_ascend, t_prune, t_both);
        label = ["default" "ascending" "prune" "ascending+prune"],
        marker = :circle,
        xlabel = "min_sup (% of transactions)",
        ylabel = "Time (s)",
        title = "ECLAT runtime (4 modes)",
        legend = :outertopright,
    )
    p_alloc = Plt.plot(
        percents,
        hcat(alloc_default, alloc_ascend, alloc_prune, alloc_both);
        label = ["default" "ascending" "prune" "ascending+prune"],
        marker = :circle,
        xlabel = "min_sup (% of transactions)",
        ylabel = "Allocated (MiB)",
        title = "GC bytes allocated per run (@timed, 4 modes)",
        legend = :outertopright,
    )
    fig = Plt.plot(p_time, p_alloc; layout = (2, 1), size = (800, 640))
    Plt.savefig(fig, out_png)
    return true
end

function main_compare()
    if length(ARGS) != 4
        println(
            stderr,
            "Usage: julia compare_eclat.jl <spmf_file> <a> <b> <step>\n" *
            "  a,b,step: min_sup %% of transactions, sweep [min,max] with given step.",
        )
        exit(1)
    end

    path = ARGS[1]
    a = parse(Float64, ARGS[2])
    b = parse(Float64, ARGS[3])
    step = parse(Float64, ARGS[4])

    if !isfile(path)
        println(stderr, "File not found: $path")
        exit(1)
    end

    percents = sweep_percent_range(a, b, step)
    transactions, n_tids = read_spmf(path)
    tidlst = build_tidlst(transactions, n_tids)

    n = length(percents)
    t_default = zeros(n)
    t_ascend = zeros(n)
    t_prune = zeros(n)
    t_both = zeros(n)
    alloc_default = zeros(n)
    alloc_ascend = zeros(n)
    alloc_prune = zeros(n)
    alloc_both = zeros(n)

    for (k, pct) in enumerate(percents)
        msc = min_sup_count_from_pct(pct, n_tids)
        d = benchmark_run(transactions, tidlst, msc, false, false)
        t_default[k] = d.time_s
        alloc_default[k] = d.alloc_mb
        a2 = benchmark_run(transactions, tidlst, msc, true, false)
        t_ascend[k] = a2.time_s
        alloc_ascend[k] = a2.alloc_mb
        p = benchmark_run(transactions, tidlst, msc, false, true)
        t_prune[k] = p.time_s
        alloc_prune[k] = p.alloc_mb
        ap = benchmark_run(transactions, tidlst, msc, true, true)
        t_both[k] = ap.time_s
        alloc_both[k] = ap.alloc_mb

        # Correctness checks: all 4 modes must output identical frequent itemsets.
        assert_same_frequent(d.frequent, a2.frequent, "default", "ascending", pct, msc)
        assert_same_frequent(d.frequent, p.frequent, "default", "prune", pct, msc)
        assert_same_frequent(d.frequent, ap.frequent, "default", "ascending_prune", pct, msc)
    end

    out_csv = joinpath(@__DIR__, "compare_eclat_results.csv")
    write_results_csv(
        out_csv,
        percents,
        t_default,
        t_ascend,
        t_prune,
        t_both,
        alloc_default,
        alloc_ascend,
        alloc_prune,
        alloc_both,
    )
    println("Saved table: $out_csv")

    out_png = joinpath(@__DIR__, "compare_eclat.png")
    if try_save_plots(
        percents,
        t_default,
        t_ascend,
        t_prune,
        t_both,
        alloc_default,
        alloc_ascend,
        alloc_prune,
        alloc_both,
        out_png,
    )
        println("Saved figure: $out_png")
    else
        println(stderr, "Plots not available — skipped PNG. Install: import Pkg; Pkg.add(\"Plots\")")
    end
end

main_compare()
