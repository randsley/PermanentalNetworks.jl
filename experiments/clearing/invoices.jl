# Settlement in cycles on the Romanian invoice records.
#
#     julia --project=experiments -t 4 experiments/clearing/invoices.jl <file.csv.gz>
#
# Data: P. Esteva de la Rosa (2026), Mendeley Data V1, doi:10.17632/28rbmvwsm9.1, CC BY 4.0;
# source given there: IMI, Ministry of Economics, Romania. The site asks for a browser, so
# download data/pseudonymized_atomic_invoice_records_2012_2024-02-08.csv.gz by hand. The records
# are pseudonymised, not anonymous: only totals are written.
using Dates, Printf, SHA
include("settle.jl")

const CHECKSUM = "9a835def72664e42da32fa9ebcc150d77b39180aa7127bf270de7fac092b9355"

function read_invoices(file)
    bytes2hex(open(sha256, file)) == CHECKSUM ||
        error("$file is not the published file (SHA-256 $CHECKSUM)")
    firm = Dict{String, Int}()
    code(s) = get!(firm, String(s), length(firm) + 1)
    invoices = Tuple{Date, Int, Int, Float64}[]
    open(`gzip -dc $file`) do io
        header = split(chomp(readline(io)), ',')
        col = [something(findfirst(==(c), header)) for c in
               ("issue_date", "debtor_code", "creditor_code", "amount_cents")]
        for line in eachline(io)
            f = split(line, ',')
            length(f) == length(header) || error("unexpected row: $line")
            push!(invoices, (Date(f[col[1]]), code(f[col[2]]), code(f[col[3]]),
                             parse(Int, f[col[4]]) / 100))
        end
    end
    return invoices
end

function main(file)
    invoices = read_invoices(file)
    jobs = [(; days, start = Date(y, m)) for days in (7, 30, 90) for y in 2019:2023 for m in 2:3:11]
    rows = Vector{Any}(undef, length(jobs))
    Threads.@threads :greedy for j in eachindex(jobs)
        (; days, start) = jobs[j]
        rows[j] = window_totals([(d, c, a) for (t, d, c, a) in invoices
                                 if start <= t < start + Day(days)])
    end
    open(joinpath(@__DIR__, "results", "windows.csv"), "w") do io
        println(io, "# Totals in EUR of invoices issued in each window. Computed from P. Esteva de la Rosa ",
                "(2026), doi:10.17632/28rbmvwsm9.1, CC BY 4.0, by experiments/clearing/invoices.jl, ", today())
        println(io, "days,start,", join(keys(rows[1]), ","))
        for (job, r) in zip(jobs, rows)
            println(io, job.days, ",", job.start, ",",
                    join((v isa Float64 ? @sprintf("%.0f", v) : v for v in values(r)), ","))
        end
    end
    println("days  settled/value  one cycle/settled  two firms/settled  5-20 firms  long cycle  several")
    for days in (7, 30, 90)
        R = [r for (job, r) in zip(jobs, rows) if job.days == days]
        T(k) = sum(getfield(r, k) for r in R)
        low = minimum(r.onecycle_lower / r.split for r in R if r.split > 0)
        @printf("%4d  %.3f  %.2f-%.2f (min %.2f)  %.3f  %d  %d  %d  | beyond two firms %.4f of value\n", days,
                T(:split) / T(:gross), T(:onecycle_lower) / T(:split), T(:onecycle_upper) / T(:split), low,
                T(:twofirm) / T(:split), T(:size5to20), T(:longcycle), T(:severalcycles),
                (T(:split) - T(:twofirm)) / T(:gross))
    end
end

main(only(ARGS))
