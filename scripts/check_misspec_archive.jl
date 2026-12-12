# Check that every archived optimal policy, evaluated under its own model, reproduces its
# archived cost (test for the misspecification experiments; src/misspecification.jl).
#
# Usage (from the repository root, with the archived results of the paper in output/ltmc and
# output/optimal, e.g. those of Simple-delayed-v1.0.0-results.tar.gz; ~10 minutes):
#   julia --project=. scripts/check_misspec_archive.jl [--systems=a,b,...]
# (--systems: only the rows of these systems; for tests)
#
# For every row of output/optimal (9,920 configurations x 36 cost pairs):
# - r-out-of-n: the archived best trigger best_r, evaluated with the archived cost-free
#   quantities of output/ltmc, reproduces ltmc_best_r;
# - count-based: the archived policy count_policy, evaluated under the model of its row with a
#   forced pass (count_pass with `forced`, the function used for the cross-evaluations),
#   reproduces ltmc_count.
# The state-based policies are not archived (only the number of calls per level); their
# optima are recomputed in the opt_ files, which scripts/misspec_numbers.jl --archive
# compares with the archived ltmc_state. Prints the largest relative errors and errors if one
# exceeds 1e-12. Appends its output to output/misspec_archive_check.txt.

using SimpleDelayed
using Printf

function main()
    systems = load_systems()
    grid = read_grid()
    for a in ARGS
        startswith(a, "--systems=") || error("unknown argument $(a)")
        keep = Set(parse.(Int, split(a[length("--systems=") + 1:end], ',')))
        grid = filter(r -> r.system in keep, grid)
    end
    maxr = 0.0; maxc = 0.0; nrows = 0; ncells = 0
    worst = nothing
    t0 = time()
    cache = Dict()
    for row in grid
        sys = get_system(systems, row.system); n = ncomponents(sys)
        sf = read_signature_file(signature_path(sys))
        ores = read_optimal_output(row_output_path(row.row_id; dir = OPTIMAL_DIR))
        lres = read_row_output(row_output_path(row.row_id))
        cf = closed_forms(lfmo_model(row.model, row.beta), n)
        d = Delay(row.delay_type, parse(Float64, row.delay))
        cm = CountModel(sf.W, cf, d)
        c(name) = findfirst(==(name), ores.header)
        for rr in ores.rows
            ρ = parse(Float64, rr[c("ratio")]); σ = parse(Float64, rr[c("setup")])
            costs = Costs(n; ratio = ρ, setup = σ)
            L = ltmc(lres.p_fail, lres.e_nfail, lres.e_trep, n; ratio = ρ, setup = σ)
            r = parse(Int, rr[c("best_r")])
            er = abs(L[findfirst(==(r), lres.r)] / parse(Float64, rr[c("ltmc_best_r")]) - 1)
            pol = rr[c("count_policy")]
            _, cc, ll = count_pass(cm, costs, 0.0; forced = f -> pol[f + 1] == 'C')
            ec = abs((cc / ll) / parse(Float64, rr[c("ltmc_count")]) - 1)
            maxr = max(maxr, er)
            ec > maxc && (maxc = ec; worst = (row.row_id, ρ, σ))
            ncells += 1
        end
        nrows += 1
        nrows % 1000 == 0 && (println("$(nrows) rows, $(round(time() - t0; digits = 1)) s"); flush(stdout))
    end
    msg = @sprintf("archive check: %d configurations, %d cells; largest relative error of the best trigger under its own model %.3g; of the archived count-based policy under its own model %.3g (row, ratio, setup = %s)",
                   nrows, ncells, maxr, maxc, string(worst))
    println(msg)
    open(joinpath(dirname(OPTIMAL_DIR), "misspec_archive_check.txt"), "a") do io
        println(io, msg)
    end
    maxr <= 1e-12 && maxc <= 1e-12 || error("archive check failed")
end

main()
