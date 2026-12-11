# Rebuild every number, table and figure file of the misspecification experiments (what it
# costs to set the repair policy with the wrong failure model; src/misspecification.jl) from
# the raw files output/misspec/opt_*.csv and cross_*.csv.
#
# Usage (from the repository root; about a minute):
#   julia --project=. scripts/misspec_numbers.jl [--dir=output/misspec] [--archive]
#
# Writes everything it prints to output/misspec_numbers.txt and the data of the candidate
# figure to output/figures/misspec_*.dat. With --archive it also reads output/ltmc/ and
# output/optimal/ (the archived results of the paper, Zenodo v1.0.0/v1.0.1) and checks that
# (i) the best trigger and the cost under the true model of the planner's trigger, recomputed
# from the archived cost-free quantities of output/ltmc, equal those of the cross files (so the
# r-out-of-n numbers come from the archive), and (ii) the optima of the opt files equal the
# archived ones (best_r, ltmc_best_r, ltmc_count, count_policy, and ltmc_state where both exist),
# and it reports the value of knowing which components failed for n <= 27 from the archive.
#
# Conventions, as in scripts/paper_numbers.jl: c_sys = 1; the 36 cost pairs with c_set/c_sys
# > 0; the best trigger is the smallest minimizer; medians and percentiles with linear
# interpolation (type 7); shares of cases above 1% and 5%; "positive" means above 1e-9.
# Excess cost of planner X under truth Y in a class: g_Y(policy of X) / (optimum of the class
# under Y) - 1. Gains of the paper, on the same cells: 1 - g*_count/g*_r and 1 - g*_state/g*_r
# under the true model.

using SimpleDelayed
using Printf

const ARGS_D = Dict(begin
    k, v = occursin('=', a) ? split(a[3:end], '='; limit = 2) : (a[3:end], "")
    String(k) => String(v)
end for a in ARGS if startswith(a, "--"))
const DIR = abspath(get(ARGS_D, "dir", MISSPEC_DIR))
const ARCHIVE = haskey(ARGS_D, "archive")
const OUTPUT_ROOT = dirname(OPTIMAL_DIR)
const OUT = joinpath(OUTPUT_ROOT, "misspec_numbers.txt")
const FIG_DIR = joinpath(OUTPUT_ROOT, "figures")
const LOG = IOBuffer()
say(xs...) = (println(xs...); println(LOG, xs...))

function quantile7(x::AbstractVector{<:Real}, p::Real)
    isempty(x) && return NaN
    y = sort(x)
    h = (length(y) - 1) * p + 1
    lo = floor(Int, h); hi = min(lo + 1, length(y))
    return y[lo] + (h - lo) * (y[hi] - y[lo])
end
pc(x) = isnan(x) ? "   --" : @sprintf("%5.2f", 100 * x)
share(f, x) = isempty(x) ? NaN : count(f, x) / length(x)

"median, p90, p99, max, share > 1e-9, > 1%, > 5% (in %), and N"
function stats(x)
    isempty(x) && return (med = NaN, p90 = NaN, p99 = NaN, max = NaN, pos = NaN, s1 = NaN, s5 = NaN, N = 0)
    (med = quantile7(x, 0.5), p90 = quantile7(x, 0.9), p99 = quantile7(x, 0.99), max = maximum(x),
     pos = share(>(1e-9), x), s1 = share(>(0.01), x), s5 = share(>(0.05), x), N = length(x))
end
const STATS_HEAD = @sprintf("%-28s %7s %6s %6s %6s %7s %7s %6s %6s", "", "N", "med", "p90", "p99", "max", ">1e-9", ">1%", ">5%")
statline(label, s) = @sprintf("%-28s %7d %s %s %s %7s %7s %s %s", label, s.N, pc(s.med), pc(s.p90), pc(s.p99),
                              pc(s.max), pc(s.pos), pc(s.s1), pc(s.s5))

# ------------------------------------------------------------------------------------------
# Read the files
# ------------------------------------------------------------------------------------------
const CFGS = misspec_configs()
const CFG_IDX = Dict(c => i for (i, c) in enumerate(CFGS))
const COST_IDX = Dict((string(ρ), string(σ)) => i for (i, (ρ, σ)) in enumerate(MISSPEC_COSTS))
const PART_CODE = Dict("D" => 0, "A" => 1, "B" => 2, "C" => 3)
const GROUPS = misspec_groups()
const NOF = Dict(s.id => ncomponents(s) for s in load_systems())
const DELAY_TYPES = ["none", "exp", "det", "insp"]
const DELAY_VALUES = ["0.01", "0.03", "0.1", "0.3", "1"]

struct Opt
    best_r::Array{Int,3}; g_r::Array{Float64,3}; g_corr::Array{Float64,3}; g_c::Array{Float64,3}
    first::Array{Int,3}; policy::Array{String,3}; g_s::Array{Float64,3}
end

function _meta_and_rows(path)
    meta = Dict{String,String}(); rows = Vector{SubString{String}}[]
    header = nothing
    for line in eachline(path)
        if startswith(line, "#")
            m = match(r"^#\s*([A-Za-z_]+)\s*=\s*(.*)$", line)
            m === nothing || (meta[m.captures[1]] = strip(m.captures[2]))
        elseif header === nothing
            header = split(line, ',')
        elseif !isempty(line)
            push!(rows, split(line, ','))
        end
    end
    get(meta, "misspec_version", "") == string(MISSPEC_VERSION) || error("$(path): wrong misspec_version")
    return meta, header, rows
end

G = length(GROUPS); K = length(CFGS); NP = length(MISSPEC_COSTS)
opt = Opt(zeros(Int, G, K, NP), fill(NaN, G, K, NP), fill(NaN, G, K, NP), fill(NaN, G, K, NP),
          zeros(Int, G, K, NP), fill("", G, K, NP), fill(NaN, G, K, NP))
# cross lines, as columns
cg = Int[]; cpart = Int8[]; cx = Int[]; cy = Int[]; cip = Int[]
vr = Float64[]; vc = Float64[]; vs = Float64[]
metas = Dict{Int,Dict{String,String}}()
missing_groups = Int[]
for (gi, g) in enumerate(GROUPS)
    po = misspec_opt_path(g; dir = DIR); px = misspec_cross_path(g; dir = DIR)
    if !(isfile(po) && isfile(px))
        push!(missing_groups, gi); continue
    end
    meta, h, rows = _meta_and_rows(po)
    h == MISSPEC_OPT_HEADER || error("$(po): header")
    for r in rows
        k = CFG_IDX[(r[1], r[2])]; ip = COST_IDX[(r[3], r[4])]
        opt.best_r[gi, k, ip] = parse(Int, r[5]); opt.g_r[gi, k, ip] = parse(Float64, r[6])
        opt.g_corr[gi, k, ip] = parse(Float64, r[7]); opt.g_c[gi, k, ip] = parse(Float64, r[8])
        opt.first[gi, k, ip] = parse(Int, r[9]); opt.policy[gi, k, ip] = r[10]
        opt.g_s[gi, k, ip] = parse(Float64, r[11])
    end
    meta, h, rows = _meta_and_rows(px)
    h == MISSPEC_CROSS_HEADER || error("$(px): header")
    metas[gi] = meta
    for r in rows
        push!(cg, gi); push!(cpart, PART_CODE[r[1]]); push!(cx, CFG_IDX[(r[2], r[3])]); push!(cy, CFG_IDX[(r[4], r[5])])
        push!(cip, COST_IDX[(r[6], r[7])])
        push!(vr, parse(Float64, r[8])); push!(vc, parse(Float64, r[9])); push!(vs, parse(Float64, r[10]))
    end
end
NX = length(cg)

say("Misspecified failure models: numbers rebuilt from ", DIR)
say("groups: ", G - length(missing_groups), " of ", G, " complete; cross lines: ", NX)
isempty(missing_groups) || say("MISSING groups: ", [GROUPS[i] for i in missing_groups])
say("largest |policy of a model under the same model / its optimum - 1|: ",
    maximum(parse(Float64, m["diagonal_max"]) for m in values(metas)))
say("smallest excess cost (raw, before any rounding): ", minimum(parse(Float64, m["excess_min"]) for m in values(metas)))
say("largest engine check (closed forms vs chain): probabilities ",
    maximum(parse(Float64, m["engine_check_prob"]) for m in values(metas)), ", relative ",
    maximum(parse(Float64, m["engine_check_rel"]) for m in values(metas)))
say("state-based cross-evaluations for systems ", sort(unique(GROUPS[gi].system for (gi, m) in metas if m["state_based"] == "true")))
say("CPU time: ", @sprintf("%.1f", sum(parse(Float64, m["seconds"]) for m in values(metas)) / 3600), " h in the groups; peak memory ",
    maximum(parse(Float64, m["maxrss_mb"]) for m in values(metas)), " MB")

# excess costs and labels per cross line
ex_r = [vr[i] / opt.g_r[cg[i], cy[i], cip[i]] - 1 for i in 1:NX]
ex_c = [vc[i] / opt.g_c[cg[i], cy[i], cip[i]] - 1 for i in 1:NX]
ex_s = [vs[i] / opt.g_s[cg[i], cy[i], cip[i]] - 1 for i in 1:NX]       # NaN where not computed
r_plan = [opt.best_r[cg[i], cx[i], cip[i]] for i in 1:NX]; r_true = [opt.best_r[cg[i], cy[i], cip[i]] for i in 1:NX]
f_plan = [opt.first[cg[i], cx[i], cip[i]] for i in 1:NX]; f_true = [opt.first[cg[i], cy[i], cip[i]] for i in 1:NX]
gain_c = [1 - opt.g_c[cg[i], cy[i], cip[i]] / opt.g_r[cg[i], cy[i], cip[i]] for i in 1:NX]   # paper: count over best r
gain_s = [1 - opt.g_s[cg[i], cy[i], cip[i]] / opt.g_r[cg[i], cy[i], cip[i]] for i in 1:NX]   # paper: state over best r
dtype = [GROUPS[cg[i]].delay_type for i in 1:NX]; dval = [GROUPS[cg[i]].delay for i in 1:NX]
nsys = [NOF[GROUPS[cg[i]].system] for i in 1:NX]
xmod = [CFGS[cx[i]][1] for i in 1:NX]; ymod = [CFGS[cy[i]][1] for i in 1:NX]
xbeta = [CFGS[cx[i]][2] for i in 1:NX]; ybeta = [CFGS[cy[i]][2] for i in 1:NX]
rho = [MISSPEC_COSTS[cip[i]][1] for i in 1:NX]; sig = [MISSPEC_COSTS[cip[i]][2] for i in 1:NX]
hasS = .!isnan.(ex_s)

const CLASSES = [("r-out-of-n", ex_r), ("count-based", ex_c), ("state-based", ex_s)]
sel(mask, v) = [v[i] for i in eachindex(v) if mask[i] && !isnan(v[i])]
const MODELS6 = collect(MODELS[2:end])
const BETAS = ["0.01", "0.05", "0.1", "0.2", "0.5"]
bpc(b) = string(round(Int, 100 * parse(Float64, b))) * "%"

function breakdown(title, base)
    say("\n", title)
    for (cname, ex) in CLASSES
        all(i -> !base[i] || isnan(ex[i]), 1:NX) && continue
        say("  class: ", cname, cname == "state-based" ? " (systems with n <= 22 only)" : "")
        say("  ", STATS_HEAD)
        say("  ", statline("all", stats(sel(base, ex))))
        for m in MODELS6
            say("  ", statline("true " * m, stats(sel(base .& (ymod .== m), ex))))
        end
        for b in BETAS
            say("  ", statline("beta " * bpc(b), stats(sel(base .& (ybeta .== b), ex))))
        end
        for t in DELAY_TYPES
            say("  ", statline("delay " * t, stats(sel(base .& (dtype .== t), ex))))
        end
        for t in DELAY_TYPES[2:end], d in DELAY_VALUES
            say("  ", statline("delay " * t * " " * d, stats(sel(base .& (dtype .== t) .& (dval .== d), ex))))
        end
        for ρ in OPT_RATIOS
            say("  ", statline(@sprintf("n c_cmp/c_sys = %.3g", ρ), stats(sel(base .& (rho .== ρ), ex))))
        end
        for σ in OPT_SETUPS
            say("  ", statline(@sprintf("c_set/c_sys = %.3g", σ), stats(sel(base .& (sig .== σ), ex))))
        end
        for nn in sort(unique(nsys[base]))
            say("  ", statline("n = $(nn)", stats(sel(base .& (nsys .== nn), ex))))
        end
    end
end

function triggers(title, base)
    say("\n", title)
    for (cname, P, T, ex) in (("r-out-of-n (trigger r)", r_plan, r_true, ex_r),
                              ("count-based (first count at which it calls)", f_plan, f_true, ex_c))
        idx = findall(base); N = length(idx)
        diff = count(i -> P[i] != T[i], idx)
        early = count(i -> P[i] < T[i], idx); late = count(i -> P[i] > T[i], idx)
        costly = filter(i -> ex[i] > 1e-9, idx)
        ce = count(i -> P[i] < T[i], costly); cl = count(i -> P[i] > T[i], costly)
        say(@sprintf("  %-45s N = %d: differs in %.2f%% (too early %.2f%%, too late %.2f%%); with excess > 1e-9: %.2f%% (too early %.2f%%, too late %.2f%%, same %.2f%%)",
                     cname, N, 100 * diff / N, 100 * early / N, 100 * late / N, 100 * length(costly) / N,
                     100 * ce / N, 100 * cl / N, 100 * (length(costly) - ce - cl) / N))
        for b in BETAS
            idb = filter(i -> ybeta[i] == b, idx); Nb = length(idb)
            say(@sprintf("    beta %-4s too early %.2f%%, too late %.2f%%", bpc(b),
                         100 * count(i -> P[i] < T[i], idb) / Nb, 100 * count(i -> P[i] > T[i], idb) / Nb))
        end
    end
end

# ------------------------------------------------------------------------------------------
# (A) ignoring common-cause failures: planner [Exp]
# ------------------------------------------------------------------------------------------
A = cpart .== 1
breakdown("(A) Planner [Exp], true model each of the six models and each beta: excess cost (%)", A)
triggers("(A) Planner [Exp]: trigger chosen under [Exp] vs. the optimum under the true model", A)

# ------------------------------------------------------------------------------------------
# (B) pairwise beta factor only: cross matrices
# ------------------------------------------------------------------------------------------
B = cpart .== 2
offB = B .& (cx .!= cy)
breakdown("(B) Planner and true model among the six models, same beta, planner != truth: excess cost (%)", offB)
triggers("(B) planner != truth, same beta", offB)
say("\n(B) [LSh] is the beta-factor model of IEC 61508 (Psi(x) = (1 - beta) x + beta: a common shock at rate beta kills all surviving components).")
for (cname, ex) in CLASSES
    for (stname, f) in (("median", x -> quantile7(x, 0.5)), ("p90", x -> quantile7(x, 0.9)),
                        ("p99", x -> quantile7(x, 0.99)), ("max", x -> isempty(x) ? NaN : maximum(x)),
                        ("share > 1%", x -> share(>(0.01), x)))
        say("\n(B) cross matrix, class ", cname, ", ", stname, " of the excess cost (%), rows = planner X, columns = true Y",
            cname == "state-based" ? " (n <= 22)" : "", "; ** marks [LSh]")
        for b in BETAS
            say("  beta = ", bpc(b))
            say("  ", @sprintf("%-10s", "X \\ Y"), join((@sprintf("%9s", m) for m in MODELS6)))
            for mx in MODELS6
                vals = [f(sel(B .& (ybeta .== b) .& (xmod .== mx) .& (ymod .== my), ex)) for my in MODELS6]
                say("  ", @sprintf("%-10s", (mx == "LSh" ? "**" : "") * mx), join((@sprintf("%9s", pc(v)) for v in vals)))
            end
        end
    end
end

# ------------------------------------------------------------------------------------------
# (C) misestimated beta within the true family
# ------------------------------------------------------------------------------------------
C = cpart .== 3
breakdown("(C) Planner = true model with another beta: excess cost (%)", C)
for (cname, ex) in CLASSES[1:2]
    for (stname, f) in (("median", x -> quantile7(x, 0.5)), ("p90", x -> quantile7(x, 0.9)), ("max", x -> isempty(x) ? NaN : maximum(x)))
        say("\n(C) class ", cname, ", ", stname, " of the excess cost (%), rows = planner's beta, columns = true beta, over the six models")
        say("  ", @sprintf("%-8s", "X \\ Y"), join((@sprintf("%8s", bpc(b)) for b in BETAS)))
        for bx in BETAS
            vals = [bx == by ? NaN : f(sel(C .& (xbeta .== bx) .& (ybeta .== by), ex)) for by in BETAS]
            say("  ", @sprintf("%-8s", bpc(bx)), join((@sprintf("%8s", pc(v)) for v in vals)))
        end
    end
end
triggers("(C) misestimated beta", C)

# ------------------------------------------------------------------------------------------
# Comparison with the two gains of the paper, on the same cells
# ------------------------------------------------------------------------------------------
say("\nComparison with the gains of the paper, under the true model, on the cells of (A) (the 30 configurations",
    " with a common-cause model, all systems, delays and 36 cost pairs); state-based on the systems with n <= 22")
say("  ", STATS_HEAD)
# one value per true cell (configuration x pair): (A) has exactly one line per true cell
say("  ", statline("gain count over best r", stats(sel(A, gain_c))))
say("  ", statline("gain state over best r", stats(sel(A .& hasS, gain_s))))
for (cname, ex) in CLASSES
    say("  ", statline("(A) excess " * cname, stats(sel(cname == "state-based" ? A .& hasS : A, ex))))
end
for b in BETAS
    say("  beta = ", bpc(b))
    m = A .& (ybeta .== b)
    say("  ", statline("  gain count over best r", stats(sel(m, gain_c))))
    say("  ", statline("  gain state over best r", stats(sel(m .& hasS, gain_s))))
    say("  ", statline("  (A) excess r-out-of-n", stats(sel(m, ex_r))))
    say("  ", statline("  (A) excess count-based", stats(sel(m, ex_c))))
    say("  ", statline("  (A) excess state-based", stats(sel(m .& hasS, ex_s))))
    mb = B .& (ybeta .== b) .& (xmod .== "LSh") .& (cx .!= cy)
    say("  ", statline("  [LSh] planner, r-out-of-n", stats(sel(mb, ex_r))))
    say("  ", statline("  [LSh] planner, count-based", stats(sel(mb, ex_c))))
end
for t in DELAY_TYPES
    say("  delay ", t)
    m = A .& (dtype .== t)
    say("  ", statline("  gain count over best r", stats(sel(m, gain_c))))
    say("  ", statline("  gain state over best r", stats(sel(m .& hasS, gain_s))))
    say("  ", statline("  (A) excess r-out-of-n", stats(sel(m, ex_r))))
    say("  ", statline("  (A) excess count-based", stats(sel(m, ex_c))))
end
# the same gains over all 31 configurations (as in the paper; state-based n <= 22 here)
allg_c = vec([1 - opt.g_c[g, k, ip] / opt.g_r[g, k, ip] for g in 1:G, k in 1:K, ip in 1:NP if !(g in missing_groups)])
allg_s = filter(!isnan, vec([1 - opt.g_s[g, k, ip] / opt.g_r[g, k, ip] for g in 1:G, k in 1:K, ip in 1:NP if !(g in missing_groups)]))
say("  paper's sets (all 31 configurations): gain count over best r ", statline("", stats(allg_c)))
say("  paper's sets, state-based for n <= 22 only:                ", statline("", stats(allg_s)))

# combined: planner's best trigger vs. the true count-based and state-based optima
say("\nCombined (not a class comparison): cost under the truth of the planner's best trigger relative to the true optimal count-based and state-based policies, (A)")
comb_c = [vr[i] / opt.g_c[cg[i], cy[i], cip[i]] - 1 for i in 1:NX]
comb_s = [vr[i] / opt.g_s[cg[i], cy[i], cip[i]] - 1 for i in 1:NX]
say("  ", STATS_HEAD)
say("  ", statline("r_[Exp] vs count*_Y", stats(sel(A, comb_c))))
say("  ", statline("r_[Exp] vs state*_Y (n<=22)", stats(sel(A, comb_s))))

# ------------------------------------------------------------------------------------------
# Reproduce the paragraph "Robustness to the failure model" of the supplement (r-out-of-n,
# planners [Exp] and [LSh], true model with the same beta, 95th percentile and maximum)
# ------------------------------------------------------------------------------------------
say("\nSupplement, paragraph 'Robustness to the failure model' (r-out-of-n): median / p95 / max (%) per true model")
for (pname, mask) in (("[Exp]", A), ("[LSh]", B .& (xmod .== "LSh") .& (cx .!= cy)))
    for b in BETAS
        say("  planner ", pname, ", beta = ", bpc(b), ": ",
            join((m * " " * pc(quantile7(sel(mask .& (ybeta .== b) .& (ymod .== m), ex_r), 0.5)) * "/" *
                  pc(quantile7(sel(mask .& (ybeta .== b) .& (ymod .== m), ex_r), 0.95)) * "/" *
                  pc(maximum(sel(mask .& (ybeta .== b) .& (ymod .== m), ex_r))) for m in MODELS6 if !(pname == "[LSh]" && m == "LSh")), "; "))
    end
end

# ------------------------------------------------------------------------------------------
# Figure data: excess cost by beta for the planners [Exp] and [LSh], with the gains of the paper
# ------------------------------------------------------------------------------------------
mkpath(FIG_DIR)
open(joinpath(FIG_DIR, "misspec_beta.dat"), "w") do io
    println(io, "beta exp_r_med exp_r_p90 exp_r_p99 exp_r_max exp_c_med exp_c_p90 exp_c_p99 exp_c_max ",
            "lsh_r_med lsh_r_p90 lsh_r_p99 lsh_r_max lsh_c_med lsh_c_p90 lsh_c_p99 lsh_c_max ",
            "gainc_max gains_med gains_p90")
    for b in BETAS
        q(v) = (s = stats(v); [s.med, s.p90, s.p99, s.max])
        mA = A .& (ybeta .== b); mL = B .& (ybeta .== b) .& (xmod .== "LSh") .& (cx .!= cy)
        vals = vcat(q(sel(mA, ex_r)), q(sel(mA, ex_c)), q(sel(mL, ex_r)), q(sel(mL, ex_c)),
                    [maximum(sel(mA, gain_c)), quantile7(sel(mA .& hasS, gain_s), 0.5), quantile7(sel(mA .& hasS, gain_s), 0.9)])
        println(io, 100 * parse(Float64, b), " ", join((@sprintf("%.4f", 100 * v) for v in vals), " "))
    end
end
say("\nwrote ", joinpath(FIG_DIR, "misspec_beta.dat"))
# the same on the systems with n <= 27, to set against the state-based gain of the archive (misspec_beta27.dat)
open(joinpath(FIG_DIR, "misspec_beta_n27.dat"), "w") do io
    println(io, "beta exp_r_med exp_r_p90 exp_r_p99 exp_r_max exp_c_med exp_c_p90 exp_c_p99 exp_c_max ",
            "lsh_r_med lsh_r_p90 lsh_r_p99 lsh_r_max lsh_c_med lsh_c_p90 lsh_c_p99 lsh_c_max gainc_max")
    for b in BETAS
        q(v) = (s = stats(v); [s.med, s.p90, s.p99, s.max])
        n27 = nsys .<= 27
        mA = A .& (ybeta .== b) .& n27; mL = B .& (ybeta .== b) .& (xmod .== "LSh") .& (cx .!= cy) .& n27
        vals = vcat(q(sel(mA, ex_r)), q(sel(mA, ex_c)), q(sel(mL, ex_r)), q(sel(mL, ex_c)), [maximum(sel(mA, gain_c))])
        println(io, 100 * parse(Float64, b), " ", join((@sprintf("%.4f", 100 * v) for v in vals), " "))
    end
end
say("wrote ", joinpath(FIG_DIR, "misspec_beta_n27.dat"))

# ------------------------------------------------------------------------------------------
# Checks against the archived results
# ------------------------------------------------------------------------------------------
function archive_checks()
    say("\nChecks against the archived results (output/ltmc, output/optimal)")
    grid = read_grid()
    rowid = Dict((r.system, r.model, r.beta, r.delay_type, r.delay) => r.row_id for r in grid)
    maxd_r = 0.0; maxd_rx = 0.0; nbest = 0; nopt = 0; maxd_c = 0.0; npol = 0; maxd_s = 0.0; ns = 0
    voi27 = Float64[]; voi27_beta = String[]; voi27_type = String[]
    Lcache = Dict{Tuple{Int,Int},Tuple{Vector{Int},Matrix{Float64}}}()   # (group, config) -> (r, L[r index, ip])
    function Larch(gi, k)
        get!(Lcache, (gi, k)) do
            g = GROUPS[gi]; m, b = CFGS[k]
            res = read_row_output(row_output_path(rowid[(g.system, m, b, g.delay_type, g.delay)]))
            n = NOF[g.system]
            L = zeros(length(res.r), NP)
            for (ip, (ρ, σ)) in enumerate(MISSPEC_COSTS)
                L[:, ip] = ltmc(res.p_fail, res.e_nfail, res.e_trep, n; ratio = ρ, setup = σ)
            end
            (res.r, L)
        end
    end
    for gi in 1:G
        gi in missing_groups && continue
        g = GROUPS[gi]
        for k in 1:K
            rs, L = Larch(gi, k)
            m, b = CFGS[k]
            ores = read_optimal_output(row_output_path(rowid[(g.system, m, b, g.delay_type, g.delay)]; dir = OPTIMAL_DIR))
            c(name) = findfirst(==(name), ores.header)
            for rr in ores.rows
                ip = COST_IDX[(rr[c("ratio")], rr[c("setup")])]
                ib = argmin(L[:, ip])
                nbest += rs[ib] == opt.best_r[gi, k, ip]
                maxd_r = max(maxd_r, abs(L[ib, ip] / opt.g_r[gi, k, ip] - 1))
                nopt += (rr[c("best_r")] == string(opt.best_r[gi, k, ip])) && (parse(Float64, rr[c("ltmc_best_r")]) == opt.g_r[gi, k, ip])
                maxd_c = max(maxd_c, abs(parse(Float64, rr[c("ltmc_count")]) / opt.g_c[gi, k, ip] - 1))
                npol += rr[c("count_policy")] == opt.policy[gi, k, ip]
                gs = parse(Float64, rr[c("ltmc_state")])
                if !isnan(gs)
                    if k >= 2
                        push!(voi27, 1 - gs / parse(Float64, rr[c("ltmc_best_r")]))
                        push!(voi27_beta, b); push!(voi27_type, g.delay_type)
                    end
                    if !isnan(opt.g_s[gi, k, ip])
                        maxd_s = max(maxd_s, abs(gs / opt.g_s[gi, k, ip] - 1)); ns += 1
                    end
                end
            end
        end
    end
    for i in 1:NX
        rs, L = Larch(cg[i], cy[i])
        maxd_rx = max(maxd_rx, abs(L[findfirst(==(r_plan[i]), rs), cip[i]] / vr[i] - 1))
    end
    ncell = (G - length(missing_groups)) * K * NP
    say("  best trigger from output/ltmc equals that of the opt files in ", nbest, " of ", ncell,
        " cells; largest relative difference of its cost ", maxd_r)
    say("  cost under the truth of the planner's trigger, from output/ltmc vs. cross files: largest relative difference ", maxd_rx)
    say("  output/optimal: best_r and ltmc_best_r identical in ", nopt, " of ", ncell, " cells; ltmc_count largest relative difference ",
        maxd_c, "; count_policy identical in ", npol, " of ", ncell, "; ltmc_state largest relative difference ", maxd_s, " (", ns, " cells)")
    say("  value of knowing which components failed, n <= 27, the 30 common-cause configurations (archive): ",
        statline("", stats(voi27)))
    # the comparison of (A) with the value of knowing which components failed on the same cells, n <= 27
    say("\nComparison on the same cells, n <= 27 (state-based gain from the archive; excess of (A) restricted to n <= 27)")
    say("  ", STATS_HEAD)
    A27 = A .& (nsys .<= 27)
    say("  ", statline("gain state over best r", stats(voi27)))
    say("  ", statline("(A) excess r-out-of-n", stats(sel(A27, ex_r))))
    say("  ", statline("(A) excess count-based", stats(sel(A27, ex_c))))
    for b in BETAS
        say("  beta = ", bpc(b))
        say("  ", statline("  gain state over best r", stats(voi27[voi27_beta .== b])))
        say("  ", statline("  gain count over best r", stats(sel(A27 .& (ybeta .== b), gain_c))))
        say("  ", statline("  (A) excess r-out-of-n", stats(sel(A27 .& (ybeta .== b), ex_r))))
        say("  ", statline("  (A) excess count-based", stats(sel(A27 .& (ybeta .== b), ex_c))))
    end
    for t in DELAY_TYPES
        say("  delay ", t)
        say("  ", statline("  gain state over best r", stats(voi27[voi27_type .== t])))
        say("  ", statline("  (A) excess r-out-of-n", stats(sel(A27 .& (dtype .== t), ex_r))))
    end
    open(joinpath(FIG_DIR, "misspec_beta27.dat"), "w") do io
        println(io, "beta gains27_med gains27_p90 gains27_p99 gains27_max exp27_r_med exp27_r_p90 exp27_r_p99 exp27_r_max ",
                "exp27_c_p90 exp27_c_p99 exp27_c_max gainc27_max")
        for b in BETAS
            v = voi27[voi27_beta .== b]; m = A27 .& (ybeta .== b)
            er = sel(m, ex_r); ec = sel(m, ex_c)
            vals = [quantile7(v, 0.5), quantile7(v, 0.9), quantile7(v, 0.99), maximum(v),
                    quantile7(er, 0.5), quantile7(er, 0.9), quantile7(er, 0.99), maximum(er),
                    quantile7(ec, 0.9), quantile7(ec, 0.99), maximum(ec), maximum(sel(m, gain_c))]
            println(io, 100 * parse(Float64, b), " ", join((@sprintf("%.4f", 100 * x) for x in vals), " "))
        end
    end
    say("wrote ", joinpath(FIG_DIR, "misspec_beta27.dat"))
end
ARCHIVE && archive_checks()

mkpath(dirname(OUT))
write(OUT, take!(LOG))
println("wrote ", OUT)
