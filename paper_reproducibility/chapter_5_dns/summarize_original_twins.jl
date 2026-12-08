# Verify summaries of the original saved surrogates; this does not regenerate them.
using JSON, Printf, Statistics
files = sort(filter(f -> endswith(f, ".json"), readdir(joinpath(@__DIR__, "results", "identical_twin"); join=true)))
length(files) == 6 || error("Expected six case files")
for path in files
    result = JSON.parsefile(path)
    for (key, expected) in (("kstar", 100), ("kwind", 50))
        item = result[key]; samples = item["surrogate"]; summary = item["summary"]
        length(samples) == expected || error("Unexpected sample count: $(path) $(key)")
        stresses = [s["stress_percent"] for s in samples]
        offsets = [s["offset_bottom_percent"] for s in samples]
        for (a, b) in ((median(stresses), summary["stress_median"]), (maximum(stresses), summary["stress_max"]), (median(offsets), summary["offset_median"]), (maximum(offsets), summary["offset_max"]))
            isapprox(a, b; atol=1e-12, rtol=1e-12) || error("Archived summary mismatch in $(path) $(key)")
        end
        @printf("%s %s: n=%d stress median/max %.2f / %.2f, flux median/max %.2f / %.2f (%%)\n", result["case"], key, length(samples), median(stresses), maximum(stresses), median(offsets), maximum(offsets))
    end
end
