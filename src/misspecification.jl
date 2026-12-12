# What it costs to set the repair policy with the wrong failure model.
#
# All failure models are calibrated so that Ψ(1) = 1, so a planner always knows the
# failure rate of one component and only gets the dependence between failures wrong.
# For one system and one delay (a *group* of 31 configurations: [Exp] and the six other
# models with every β of GRID_BETAS), and for each of the 36 cost pairs with
# c_set/c_sys > 0, a planner model X chooses a policy within a class, and we evaluate
# that policy under the true model Y. The classes are:
#
# - r-out-of-n: the best trigger r_X under X (smallest minimizer, as in the paper),
#   evaluated as L_Y(r_X) with the cost-free quantities of Y;
# - count-based: the optimal count-based policy of X, read literally, i.e., the action of
#   the backward recursion at every reachable count, also at the counts that X never
#   reaches (`count_pass` with `forced`);
# - state-based (systems with n <= state_max_n): the optimal state-based policy of X,
#   recorded state by state (`state_pass` with `record`) and evaluated under Y with
#   `state_pass` with `forced`.
#
# The excess cost of X under Y in a class is g_Y(π_X) / g*_Y − 1, where g*_Y is the
# optimum of the class under Y; the post-processing (scripts/misspec_numbers.jl)
# computes it from the two files written per group:
#
#   opt_<group>.csv    one line per configuration and cost pair: the optima of the three
#                      classes under that configuration (best_r, ltmc_best_r,
#                      ltmc_corrective, ltmc_count, count_first, count_policy, ltmc_state,
#                      iters_state), computed exactly as in run_optimal_row;
#   cross_<group>.csv  one line per (part, planner X, true model Y) and cost pair: the
#                      long-term mean cost under Y of the policy of X in each class
#                      (ltmc_r, ltmc_count, ltmc_state; NaN where not computed).
#
# Parts (MISSPEC_PAIRS):
#   D  [Exp] -> [Exp]: diagonal check;
#   A  [Exp] -> each other model and β (ignoring common-cause failures);
#   B  X -> Y, both among the six models with the same β, diagonal included (knowing only
#      the pairwise beta factor);
#   C  X -> X with another β (misestimated β within the true family; r-out-of-n and
#      count-based only).
#
# Every group checks, before writing, that the policy of a model evaluated under the
# same model reproduces its optimum (relative error <= 1e-12) and that no excess cost
# is below -1e-9 (Dinkelbach's tolerance), and errors otherwise.

const MISSPEC_DIR = joinpath(REPO_DIR, "output", "misspec")
# Version of the files written by `run_misspec_group`; readers refuse other versions.
const MISSPEC_VERSION = 1
# State-based policies are cross-evaluated for the systems with n <= MISSPEC_STATE_MAX_N
# (n <= 14 and n = 21, 22; the systems with n = 24, 26, 27 would take thousands of CPU hours).
const MISSPEC_STATE_MAX_N = 22
# The 36 cost pairs, in the order of run_optimal_row (ratio outer, setup inner).
const MISSPEC_COSTS = [(ρ, σ) for ρ in OPT_RATIOS for σ in OPT_SETUPS]

const MISSPEC_OPT_HEADER = ["model", "beta", "ratio", "setup", "best_r", "ltmc_best_r", "ltmc_corrective",
                            "ltmc_count", "count_first", "count_policy", "ltmc_state", "iters_state"]
const MISSPEC_CROSS_HEADER = ["part", "planner", "beta_planner", "truth", "beta_truth", "ratio", "setup",
                              "ltmc_r", "ltmc_count", "ltmc_state"]

"The 31 configurations of a group: [Exp] with β = 0, then every other model with every β."
misspec_configs() = vcat([("Exp", "0")], [(m, b) for m in MODELS[2:end] for b in GRID_BETAS])

"""
    misspec_pairs() -> Vector{Tuple{String,Int,Int}}

(part, planner index, truth index) into `misspec_configs()`: D (1), A (30), B (180,
diagonal included) and C (120), 331 in total.
"""
function misspec_pairs()
    cfgs = misspec_configs()
    idx = Dict(c => i for (i, c) in enumerate(cfgs))
    P = Tuple{String,Int,Int}[("D", 1, 1)]
    for m in MODELS[2:end], b in GRID_BETAS
        push!(P, ("A", 1, idx[(m, b)]))
    end
    for b in GRID_BETAS, mx in MODELS[2:end], my in MODELS[2:end]
        push!(P, ("B", idx[(mx, b)], idx[(my, b)]))
    end
    for m in MODELS[2:end], bx in GRID_BETAS, by in GRID_BETAS
        bx == by || push!(P, ("C", idx[(m, bx)], idx[(m, by)]))
    end
    return P
end

"Whether the state-based class is cross-evaluated for a part."
_state_part(part::AbstractString) = part in ("A", "B", "D")

"""
    misspec_groups(; family = "yeh2024") -> Vector{NamedTuple}

The 320 groups (system, delay_type, delay), in grid order (systems, then delays).
"""
function misspec_groups(; family::AbstractString = "yeh2024")
    seen = Set{Tuple{Int,String,String}}()
    out = NamedTuple[]
    for r in make_grid(; family = family)
        key = (r.system, r.delay_type, r.delay)
        key in seen && continue
        push!(seen, key)
        push!(out, (system = r.system, delay_type = r.delay_type, delay = r.delay))
    end
    return out
end

_group_tag(g) = "s" * lpad(g.system, 2, '0') * "_" * g.delay_type * "_" * g.delay
misspec_opt_path(g; dir::AbstractString = MISSPEC_DIR) = joinpath(dir, "opt_" * _group_tag(g) * ".csv")
misspec_cross_path(g; dir::AbstractString = MISSPEC_DIR) = joinpath(dir, "cross_" * _group_tag(g) * ".csv")

"""
    count_first(actions, kind) -> Int

The smallest count f at which the count-based policy calls (at a reachable count where
calling is allowed), or n if it never calls (corrective). For an r-out-of-n policy this is r.
"""
function count_first(act::AbstractVector{Int8}, kind::Symbol)
    for f in 0:(length(act) - 1)
        act[f + 1] == 1 && call_allowed(kind, f) && return f
    end
    return length(act)
end

"""
    run_misspec_group(group; systems, dir = MISSPEC_DIR, state_max_n = MISSPEC_STATE_MAX_N,
                      cache = Dict(), verbose = false) -> Symbol

Compute one group and write `opt_<group>.csv` and `cross_<group>.csv` atomically (the
cross file last); returns `:skipped` if the cross file exists. Only the state space is
cached between groups (by `cache`), since it depends only on the system.
"""
function run_misspec_group(group; systems::Vector{TwoTerminalSystem}, dir::AbstractString = MISSPEC_DIR,
                           state_max_n::Integer = MISSPEC_STATE_MAX_N, cache::Dict = Dict(),
                           verbose::Bool = false)
    cpath = misspec_cross_path(group; dir = dir)
    isfile(cpath) && return :skipped
    t0 = time_ns()
    sys = get_system(systems, group.system)
    n = ncomponents(sys)
    sigfile = read_signature_file(signature_path(sys))
    s = Float64.(sigfile.s)
    delay = Delay(group.delay_type, parse(Float64, group.delay))
    cfgs = misspec_configs(); K = length(cfgs)
    pairs = misspec_pairs()
    NP = length(MISSPEC_COSTS)
    costs_of = [Costs(n; ratio = ρ, setup = σ) for (ρ, σ) in MISSPEC_COSTS]

    # ---- per configuration: closed forms, r-out-of-n quantities, count model, optima
    tq = time_ns()
    rq = Vector{NTuple{4,Vector}}(undef, K)
    cms = Vector{CountModel}(undef, K)
    best_r = zeros(Int, K, NP); g_r = zeros(K, NP); g_corr = zeros(K, NP)
    acts = Matrix{Vector{Int8}}(undef, K, NP); g_c = zeros(K, NP); first_c = zeros(Int, K, NP)
    check_prob = 0.0; check_rel = 0.0; seconds_chain = 0.0
    for k in 1:K
        model = lfmo_model(cfgs[k]...)
        cf = closed_forms(model, n)
        df = delay.kind == :none ? nothing : delay_forms(cf, delay)
        rs, pf, en, et = rout_quantities(sigfile.s, cf, delay; df = df)
        T = call_tables(cf, delay; df = df)
        cms[k] = CountModel(sigfile.W, cf.R, cf.exits, T)
        rq[k] = (rs, pf, en, et)
        # independent check: the survivor-count chain engine, as in run_optimal_row
        tk = time_ns()
        _, cpf, cen, cet = rout_quantities_chain(s, cf.R, cf.exits, delay)
        Tc = call_tables_chain(cf.R, cf.exits, delay)
        check_prob = max(check_prob, max_diff(pf, cpf; relative = false), max_diff(T.pf, Tc.pf; relative = false),
                         max_diff(T.pN, Tc.pN; relative = false), max_diff(T.enF, Tc.enF; relative = false))
        check_rel = max(check_rel, max_diff(en, cen; relative = true), max_diff(et, cet; relative = true),
                        max_diff(T.enA, Tc.enA; relative = true), max_diff(T.ell, Tc.ell; relative = true))
        seconds_chain += _seconds(tk)
        for ip in 1:NP
            costs = costs_of[ip]
            L = [(costs.c_set + costs.c_cmp * en[i] + costs.c_sys * pf[i]) / et[i] for i in eachindex(rs)]
            ib = argmin(L)
            best_r[k, ip] = rs[ib]; g_r[k, ip] = L[ib]; g_corr[k, ip] = L[end]
            gc, act, _ = dinkelbach(g -> count_pass(cms[k], costs, g), L[ib])
            gc <= L[ib] * (1 + 1e-9) || error("group $(_group_tag(group)): count-based optimum above best r")
            acts[k, ip] = act; g_c[k, ip] = gc; first_c[k, ip] = count_first(act, delay.kind)
        end
    end
    check_prob <= 1e-9 && check_rel <= 1e-9 ||
        error("group $(_group_tag(group)): closed forms and chain disagree ($(check_prob), $(check_rel))")
    rs = rq[1][1]
    all(q -> q[1] == rs, rq) || error("triggers differ between configurations")
    seconds_count = _seconds(tq) - seconds_chain

    # ---- cross-evaluation: r-out-of-n and count-based
    tx = time_ns()
    NX = length(pairs)
    x_r = fill(NaN, NX, NP); x_c = fill(NaN, NX, NP); x_s = fill(NaN, NX, NP)
    for (ipair, (part, x, y)) in enumerate(pairs)
        _, pf, en, et = rq[y]
        for ip in 1:NP
            costs = costs_of[ip]
            i = findfirst(==(best_r[x, ip]), rs)
            x_r[ipair, ip] = (costs.c_set + costs.c_cmp * en[i] + costs.c_sys * pf[i]) / et[i]
            a = acts[x, ip]
            _, c, l = count_pass(cms[y], costs, 0.0; forced = f -> a[f + 1] == 1)
            x_c[ipair, ip] = c / l
        end
    end
    seconds_cross_count = _seconds(tx)

    # ---- state-based: optima with recorded policies, then forced evaluations
    do_state = n <= state_max_n
    g_s = fill(NaN, K, NP); it_s = zeros(Int, K, NP)
    seconds_states = 0.0; seconds_state_opt = 0.0; seconds_state_eval = 0.0; states_cached = false
    if do_state
        key = (:states, sys.id)
        if haskey(cache, key)
            S = cache[key]; states_cached = true
        else
            empty!(cache); GC.gc()
            ts = time_ns()
            S = StateSpace(sys)
            seconds_states = _seconds(ts)
            working_counts(S) == sigfile.W || error("$(sys.name): state space disagrees with signature file")
            cache[key] = S
        end
        N = 1 << n
        # blocks: [Exp] first (its policies are kept for parts A and D), then one β at a time,
        # so that at most 7 x 36 policies of 2^n bits are in memory
        bits = Dict{Int,Vector{BitVector}}()
        function optimize!(k)
            t = time_ns()
            pre = state_precompute(S, cms[k])
            pol = Vector{BitVector}(undef, NP)
            for ip in 1:NP
                rec = falses(N)
                gs, _, its = dinkelbach(g -> state_pass(S, cms[k], pre, costs_of[ip], g; record = rec), g_c[k, ip])
                gs <= g_c[k, ip] * (1 + 1e-9) || error("group $(_group_tag(group)): state-based optimum above count-based")
                g_s[k, ip] = gs; it_s[k, ip] = its; pol[ip] = rec
            end
            bits[k] = pol
            seconds_state_opt += _seconds(t)
            verbose && println("  state optimum $(cfgs[k]): $(round(_seconds(t); digits = 1)) s"); flush(stdout)
        end
        function evaluate!(ys)
            for y in ys
                t = time_ns()
                pre = state_precompute(S, cms[y])
                for (ipair, (part, x, yy)) in enumerate(pairs)
                    (yy == y && _state_part(part)) || continue
                    for ip in 1:NP
                        b = bits[x][ip]
                        _, c, l = state_pass(S, cms[y], pre, costs_of[ip], 0.0; forced = (z, f) -> b[z + 1])
                        x_s[ipair, ip] = c / l
                    end
                end
                seconds_state_eval += _seconds(t)
            end
        end
        optimize!(1)
        evaluate!([1])
        for b in GRID_BETAS
            ks = [k for k in 2:K if cfgs[k][2] == b]
            foreach(optimize!, ks)
            evaluate!(ks)
            foreach(k -> delete!(bits, k), ks)
            GC.gc()
        end
    end

    # ---- checks: diagonal reproduces the optimum, no excess below Dinkelbach's tolerance
    diag_max = 0.0; excess_min = Inf
    for (ipair, (part, x, y)) in enumerate(pairs), ip in 1:NP
        refs = (g_r[y, ip], g_c[y, ip], g_s[y, ip])
        vals = (x_r[ipair, ip], x_c[ipair, ip], x_s[ipair, ip])
        for (v, g) in zip(vals, refs)
            isnan(v) && continue
            e = v / g - 1
            excess_min = min(excess_min, e)
            x == y && (diag_max = max(diag_max, abs(e)))
        end
    end
    diag_max <= 1e-12 || error("group $(_group_tag(group)): a policy under its own model differs from its optimum by $(diag_max)")
    excess_min >= -1e-9 || error("group $(_group_tag(group)): negative excess cost $(excess_min)")
    seconds = _seconds(t0)

    # ---- files
    function meta(io, what)
        println(io, "# SimpleDelayed misspecification: ", what)
        println(io, "# system = ", group.system)
        println(io, "# delay_type = ", group.delay_type)
        println(io, "# delay = ", group.delay)
        println(io, "# name = ", sys.name)
        println(io, "# n_components = ", n)
        println(io, "# state_based = ", do_state)
        println(io, "# seconds = ", repr(seconds))
        println(io, "# seconds_count = ", repr(seconds_count))
        println(io, "# seconds_cross_count = ", repr(seconds_cross_count))
        println(io, "# seconds_states = ", repr(seconds_states))
        println(io, "# states_cached = ", states_cached)
        println(io, "# seconds_state_opt = ", repr(seconds_state_opt))
        println(io, "# seconds_state_eval = ", repr(seconds_state_eval))
        println(io, "# seconds_chain = ", repr(seconds_chain))
        println(io, "# maxrss_mb = ", repr(round(_maxrss_mb(); digits = 1)))
        println(io, "# engine_check_prob = ", repr(check_prob))
        println(io, "# engine_check_rel = ", repr(check_rel))
        println(io, "# diagonal_max = ", repr(diag_max))
        println(io, "# excess_min = ", repr(excess_min))
        println(io, "# misspec_version = ", MISSPEC_VERSION)
        println(io, "# optimal_version = ", OPTIMAL_VERSION)
        println(io, "# julia_version = ", VERSION)
        println(io, "# host = ", _hostname())
    end
    io = IOBuffer()
    meta(io, "optima of every configuration")
    println(io, join(MISSPEC_OPT_HEADER, ","))
    for k in 1:K, ip in 1:NP
        ρ, σ = MISSPEC_COSTS[ip]
        println(io, join((cfgs[k][1], cfgs[k][2], ρ, σ, best_r[k, ip], repr(g_r[k, ip]), repr(g_corr[k, ip]),
                          repr(g_c[k, ip]), first_c[k, ip], policy_string(acts[k, ip]), repr(g_s[k, ip]),
                          it_s[k, ip]), ","))
    end
    mkpath(dir)
    atomic_write(misspec_opt_path(group; dir = dir), take!(io))
    io = IOBuffer()
    meta(io, "cost under the true model of the policy chosen under the planner's model")
    println(io, join(MISSPEC_CROSS_HEADER, ","))
    for (ipair, (part, x, y)) in enumerate(pairs), ip in 1:NP
        ρ, σ = MISSPEC_COSTS[ip]
        println(io, join((part, cfgs[x][1], cfgs[x][2], cfgs[y][1], cfgs[y][2], ρ, σ,
                          repr(x_r[ipair, ip]), repr(x_c[ipair, ip]), repr(x_s[ipair, ip])), ","))
    end
    atomic_write(cpath, take!(io))
    return :done
end

"""
    read_misspec_file(path) -> (meta, header, rows)

Reads an opt_ or cross_ file; errors unless its `misspec_version` is MISSPEC_VERSION.
"""
function read_misspec_file(path::AbstractString)
    meta = Dict{String,String}()
    for line in eachline(path)
        startswith(line, "#") || continue
        m = match(r"^#\s*([A-Za-z_]+)\s*=\s*(.*)$", line)
        m === nothing || (meta[m.captures[1]] = strip(m.captures[2]))
    end
    get(meta, "misspec_version", "") == string(MISSPEC_VERSION) ||
        error("$(path): misspec_version $(get(meta, "misspec_version", "?")), expected $(MISSPEC_VERSION)")
    header, rows = read_simple_csv(path)
    header in (MISSPEC_OPT_HEADER, MISSPEC_CROSS_HEADER) || error("$(path): unexpected header")
    return (meta = meta, header = header, rows = rows)
end
