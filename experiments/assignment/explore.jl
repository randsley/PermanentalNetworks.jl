# Exploratory figures chosen AFTER the results were seen: why the warning failed, and how corrected Sinkhorn
# compares as a method. No verdict rests on them.
#
#     julia --project=experiments experiments/assignment/explore.jl experiments/assignment/results/<date>-main

include("include.jl")

function explore(stem; io = stdout)
    test_rows = read_rows("$stem-test.csv")
    test = decision_table(test_rows)
    println(io, "Exploratory, chosen after the results were seen; no verdict rests on these figures")
    println(io, "\nBethe's T divided by the score G, by family: median")
    for f in FAMILIES
        s = subset(test, findall(==(f), test.family))
        println(io, "  ", rpad(f, 11), _sig(median(s.T ./ s.G)))
    end
    println(io, "\nT of corrected Sinkhorn against the others: matrices where it is lower; median, 90th percentile and largest T")
    for f in (FAMILIES..., :all)
        r = filter(x -> (f === :all || x.family === f) && x.ok_corrected && x.ok_bethe && x.ok_sinkhorn, test_rows)
        lower(m) = count(x -> x.T_corrected < x[m], r)
        spread(m) = join(_sig.(quantile([x[m] for x in r], (0.5, 0.9, 1.0))), " ")
        println(io, "  ", rpad(f, 11), "of ", length(r), ": than Sinkhorn ", lower(:T_sinkhorn), ", than Bethe ", lower(:T_bethe),
            " | corrected ", spread(:T_corrected), " | Bethe ", spread(:T_bethe), " | Sinkhorn ", spread(:T_sinkhorn))
    end
end

length(ARGS) == 1 || error("give the run: experiments/assignment/results/<date>-main")
open(io -> explore(ARGS[1]; io), "$(ARGS[1])-explore.txt", "w")
print(read("$(ARGS[1])-explore.txt", String))
