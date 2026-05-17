# thuật toán eclat trong Julia - khai thác tập phổ biến
using DataStructures: OrderedDict

# ---- kiểu dữ liệu ----

"""Bộ tuple đã sắp xếp của các ID item đại diện cho một itemset."""
const Itemset = NTuple{N, Int} where N

"""
    TidList
 
Union type cho tid-list.
- Base   : `Vector{Int}`   - danh sách tid đã sắp xếp (sorted integer list)
- Cải tiến: `BitArray{1}`  - mảng bit (1 bit/tid), AND = giao nhanh theo từng word
 
Chọn qua flag `improve_bitarray` trong `build_tidlst` / `run_eclat`.
"""
const TidList = Union{Vector{Int}, BitArray{1}}

"""
    EquivClass

Một lớp tương đương dựa trên prefix
'prefix'  - k-itemset prefix chung
'atoms'   - danh sách tid-list cho từng atom trong phân lớp này
"""
struct EquivClass{T<:TidList}
    prefix :: Vector{Int} # prefix dùng chung
    atoms  :: OrderedDict{Int, T} # item -> tidlist
end

# ---- đọc file spmf ----

"""
    read_spmf(path) -> (transactions, n_tids)

Đọc file định dạng SPMF.
Trả về 'Vector{Vector{Int}}' (mỗi vector con là một transaction)
và tổng số transaction.
"""
function read_spmf(path::AbstractString)
    transactions = [
        parse.(Int, split(strip(line)))
        for line in eachline(path)
        if !isempty(strip(line))
    ]
    return transactions, length(transactions)
end

# ---- xây dựng tidlist ----

"""
    build_tidlst(transactions, n_tids) -> Dict{Int, BitArray{1}}

Chuyển danh sách transaction sang định dạng tid-list.
Mỗi item sẽ ánh xạ tới một  Vector<int> hoặc một BitArray.
"""
function build_tidlst(transactions :: Vector{Vector{Int}}, n_tids :: Int, improve_bitarray :: Bool) :: Dict{Int, <:TidList}
    improve_bitarray ? _build_bitarray(transactions, n_tids) :
                       _build_vector(transactions, n_tids)
end
 
function _build_vector(transactions :: Vector{Vector{Int}}, ::Int) :: Dict{Int, Vector{Int}}
    tidlst = Dict{Int, Vector{Int}}()
    for (tid, items) in enumerate(transactions), item in items
        push!(get!(tidlst, item, Int[]), tid)
    end
    # đảm bảo sắp xếp tăng dần
    foreach(sort!, values(tidlst))
    return tidlst
end
 
function _build_bitarray(transactions :: Vector{Vector{Int}},n_tids :: Int) :: Dict{Int, BitArray{1}}
    tidlst = Dict{Int, BitArray{1}}()
    for (tid, items) in enumerate(transactions), item in items
        if !haskey(tidlst, item)
            tidlst[item] = falses(n_tids)
        end
        tidlst[item][tid] = true
    end
    return tidlst
end


"""
    support(tidlist) -> Int

Độ hỗ trợ của một itemset = số bit được bật trong BitArray tid-list.
"""
#Base: support = số phần tử trong danh sách tid.
support(tl::Vector{Int})  :: Int = length(tl)
 
#Cải tiến: support = đếm số bit 1 bằng lệnh phần cứng, O(n_tids/64)
support(tl::BitArray{1})  :: Int = count(tl)

"""
    intersect_tidlst(a::Vector{Int}, b::Vector{Int}) -> Vector{Int}
 
Base: merge hai danh sách đã sắp xếp, O(|a|+|b|).
"""
function intersect_tidlst(a::Vector{Int}, b::Vector{Int}) :: Vector{Int}
    result = Int[]
    i, j = 1, 1
    while i <= length(a) && j <= length(b)
        if     a[i] == b[j]; push!(result, a[i]); i += 1; j += 1
        elseif a[i]  < b[j]; i += 1
        else                  j += 1
        end
    end
    return result
end
 
"""
    intersect_tidlst(a::BitArray{1}, b::BitArray{1}) -> BitArray{1}
 
Cải tiến: AND theo từng word, O(n_tids/w).
"""
intersect_tidlst(a::BitArray{1}, b::BitArray{1}) :: BitArray{1} = a .& b

# ---- thuật toán chính ----

"""
    eclat!(cls, min_sup, frequent) -> Nothing

Tìm kiếm đệ quy theo hướng bottom-up.
"""
function eclat!(
    cls :: EquivClass,
    min_sup :: Int,
    frequent :: OrderedDict{Vector{Int}, Int},
    improve_prune :: Bool = false, # cải tiến 2: cắt tỉa theo support
) :: Nothing where {T <: TidList}

    atom_items = collect(keys(cls.atoms))   # danh sách item đã sắp xếp

    for i in eachindex(atom_items)
        Ai     = atom_items[i]
        tidA   = cls.atoms[Ai]
        supA   = support(tidA)
        

        if improve_prune && supA < min_sup # cắt tỉa nếu support của Ai nhỏ hơn min_sup
            continue
        end
        Ti = OrderedDict{Int, T}()   # atom cho cấp tiếp theo của Ai

        for j in (i+1):length(atom_items)
            Aj   = atom_items[j]
            tidB = cls.atoms[Aj]
            supB = support(tidB)

            if improve_prune && min(supA, supB) < min_sup # cắt tỉa nếu support của Ai hoặc Aj nhỏ hơn min_sup
                continue
            end

            # giao tid-list bằng phép AND trên BitArray
            tidR = intersect_tidlst(tidA, tidB)   # dispatch tự động theo T
            sup  = support(tidR)

            if sup >= min_sup
                Ti[Aj] = tidR

                # lưu lại: prefix + {Ai} + {Aj} cùng support
                itemset = vcat(cls.prefix, Ai, Aj)
                frequent[itemset] = sup
            end
        end

        # đệ quy vào phân lớp [prefix + Ai] nếu có atom
        if !isempty(Ti)
            sub_cls = EquivClass(vcat(cls.prefix, Ai), Ti)
            eclat!(sub_cls, min_sup, frequent, improve_prune)
        end
    end

    return nothing
end

# ---- quy trình chính ----

"""
    run_eclat(transactions, tidlst, min_sup, improve) -> OrderedDict{Vector{Int}, Int}

Pipeline đầy đủ của Eclat:
  1. lọc các frequent 1-itemset
  2. xây dựng frequent 2-itemset
  3. chia thành các lớp tương đương theo prefix
  4. xử lý từng lớp theo thứ tự từ điển ngược
  5. đệ quy bằng 'eclat!'

Trả về một 'OrderedDict':
ánh xạ frequent itemset -> support count.
"""
function run_eclat(
    transactions :: Vector{Vector{Int}},
    tidlst       :: Dict{Int, BitArray{1}},
    min_sup      :: Int,
    improve      :: Bool = false,
    improve_prune :: Bool = false,
) :: OrderedDict{Vector{Int}, Int}

    frequent = OrderedDict{Vector{Int}, Int}()

    # frequent 1-itemsets
    if improve # cải tiến 1: sắp xếp theo support
        F1 = sort(
            [item for (item, tl) in tidlst if support(tl) >= min_sup],
            by = item -> support(tidlst[item])
        ) # tăng dần theo support
    else
        F1 = sort([item for (item, tl) in tidlst if support(tl) >= min_sup])
    end

    for item in F1
        frequent[[item]] = support(tidlst[item])
    end
    T = eltype(values(tidlst))
    # xây dựng frequent 2-itemsets cho từng lớp prefix
    for i in reverse(eachindex(F1))
        prefix_item = F1[i]
        tidA        = tidlst[prefix_item]
        supA        = support(tidA)

        # atoms: frequent 2-itemsets theo từng lớp prefix
        atoms = OrderedDict{Int, T}(
            F1[j] => intersect_tidlst(tidA, tidlst[F1[j]])
            for j in (i+1):length(F1)
            if !(improve_prune && min(supA, support(tidlst[F1[j]])) < min_sup) &&
               support(intersect_tidlst(tidA, tidlst[F1[j]])) >= min_sup
        )

        if isempty(atoms)
            continue
        end

        # lưu frequent 2-itemsets
        for (ext_item, tl) in atoms
            frequent[[prefix_item, ext_item]] = support(tl)
        end

        # đệ quy vào lớp tương đương prefix
        cls = EquivClass([prefix_item], atoms)
        eclat!(cls, min_sup, frequent, improve_prune)
    end

    return frequent
end

# ---- định dạng output ----

"""
    print_results(frequent; io)

In các frequent itemset, mỗi itemset trên một dòng:
  {1 3 5} #SUP: 4

Sắp xếp theo độ dài itemset rồi theo thứ tự từ điển, giống định dạng output của SPMF.
"""
function print_results(frequent :: OrderedDict{Vector{Int}, Int};io :: IO = stdout)
    sorted = sort(collect(frequent); by = kv -> (length(kv[1]), kv[1]))

    for (itemset, sup) in sorted
        items_str = join(itemset, " ")
        println(io, "{$items_str} #SUP: $sup")
    end
end

"""
    write_results_file(frequent, input_path)

Ghi các frequent itemset vào file 'result_[ten_file].txt'.

Định dạng mỗi dòng: 'item1 item2 ... #SUP: support'.
"""
function write_results_file(
    frequent :: OrderedDict{Vector{Int}, Int},
    input_path :: AbstractString
) :: String

    input_name  = splitext(basename(input_path))[1]
    output_path = joinpath(
        dirname(abspath(input_path)),
        "result_$(input_name).txt"
    )

    # sắp xếp theo độ dài itemset rồi theo thứ tự từ điển để dễ so sánh
    sorted = sort(collect(frequent); by = kv -> (length(kv[1]), kv[1]))

    open(output_path, "w") do io
        for (itemset, sup) in sorted
            # định dạng chuẩn SPMF
            println(io, "$(join(itemset, " ")) #SUP: $sup")
        end
    end

    return output_path
end

# ---- báo cáo hiệu năng ----

"""
    dataset_density(transactions) -> Float64

Mật độ dữ liệu =
(tổng số item trong tất cả transaction) / (số transaction * số item duy nhất).
"""
function dataset_density(transactions::Vector{Vector{Int}}) :: Float64
    n_tids  = length(transactions)
    n_items = length(union(Iterators.flatten(transactions)))
    total   = sum(length(t) for t in transactions)

    return total / (n_tids * n_items)
end

"""
    ram_usage_mb() -> Float64

Trả về lượng RAM RSS hiện tại của tiến trình (MiB).
"""
function ram_usage_mb() :: Float64
    return Sys.maxrss() / 1024^2
end

"""
    write_efficiency_report(path, min_sup_pct, min_sup_count, transactions, elapsed_s, ram_mb)

Ghi báo cáo hiệu năng vào file 'path'.
"""
function write_efficiency_report(
    report_path    :: AbstractString,
    min_sup_pct    :: Float64,
    min_sup_count  :: Int,
    transactions   :: Vector{Vector{Int}},
    elapsed_s      :: Float64,
    ram_mb         :: Float64
)
    n_tids    = length(transactions)
    n_items   = length(union(Iterators.flatten(transactions)))
    avg_len   = sum(length(t) for t in transactions) / n_tids
    density   = dataset_density(transactions)

    open(report_path, "w") do io
        println(io, "=== Báo Cáo Hiệu Năng ECLAT ===")
        println(io)

        println(io, "--- tập dữ liệu ---")
        println(io, "  Số transaction   : $n_tids")
        println(io, "  Số item duy nhất : $n_items")
        println(io, "  TB item/trans    : $(round(avg_len, digits=2))")
        println(io, "  Mật độ dữ liệu   : $(round(density * 100, digits=2)) %")

        println(io)

        println(io, "--- tham số ---")
        println(io, "  min_sup (%)      : $(round(min_sup_pct, digits=2))")
        println(io, "  min_sup (count)  : $min_sup_count")

        println(io)

        println(io, "--- hiệu năng ---")
        println(io, "  Thời gian chạy   : $(round(elapsed_s, digits=4)) s")
        println(io, "  RAM tối đa (RSS) : $(round(ram_mb, digits=2)) MiB")
    end
end

# ---- hàm main ----

"""
    main()

Cách dùng:
    julia eclat.jl <spmf_file> <min_sup_percent>

Ví dụ:
    julia eclat.jl transactions.txt 30
"""
function main()
    if length(ARGS) != 2
        println(stderr, "Cách dùng: julia eclat.jl <spmf_file> <min_sup_percent>")
        exit(1)
    end

    path = ARGS[1]
    min_sup_percent = parse(Float64, ARGS[2])

    improve_total_order = true
    improve_prune = true
    improve_bitarray = true

    if !isfile(path)
        println(stderr, "Không tìm thấy file: $path")
        exit(1)
    end

    #B1: đọc thành transaction
    transactions, n_tids = read_spmf(path)

    if !(0 < min_sup_percent <= 100)
        println(stderr, "min_sup_percent phải nằm trong khoảng (0, 100].")
        exit(1)
    end

    min_sup_count = max(1, ceil(Int, (min_sup_percent / 100) * n_tids))

    #B2: xây dựng tid-list
    tidlst = build_tidlst(transactions, n_tids, improve_bitarray)

    t_start  = time()

    #B3: chạy eclat
    frequent = run_eclat(
        transactions,
        tidlst,
        min_sup_count,
        improve_total_order, #cải tiến 1
        improve_prune #cải tiến 2
    )

    elapsed  = time() - t_start

    ram_mb = ram_usage_mb()

    println("Hoàn thành!")

    verbose = false

    if verbose
        println(
            "=== Frequent Itemsets " *
            "(min_sup = $(round(min_sup_percent, digits=2))% => $min_sup_count) ==="
        )

        println("Tổng số: $(length(frequent))\n")

        print_results(frequent)
    end

    #Ghi kết quả
    report_path = joinpath(dirname(abspath(path)), "efficient.txt")

    write_efficiency_report(report_path, min_sup_percent, min_sup_count, transactions, elapsed, ram_mb)

    result_path = write_results_file(frequent, path)

    println("Đã ghi kết quả itemset vào: $result_path")
    println("\nĐã ghi báo cáo hiệu năng vào: $report_path")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end