# Tests of src/misspecification.jl (included at the end of runtests.jl).

let systems = load_systems("yeh2024")

    @testset "misspecification: pairs, groups and count_first" begin
        cfgs = misspec_configs()
        @test length(cfgs) == 31 && cfgs[1] == ("Exp", "0")
        P = misspec_pairs()
        @test length(P) == 331
        @test count(p -> p[1] == "A", P) == 30 && count(p -> p[1] == "B", P) == 180 && count(p -> p[1] == "C", P) == 120
        @test all(p -> cfgs[p[2]][2] == cfgs[p[3]][2], filter(p -> p[1] == "B", P))       # same β
        @test all(p -> cfgs[p[2]][1] == cfgs[p[3]][1] && p[2] != p[3], filter(p -> p[1] == "C", P))
        @test all(p -> p[2] == 1, filter(p -> p[1] in ("A", "D"), P))
        @test length(misspec_groups()) == 320 && length(unique(misspec_groups())) == 320
        @test length(MISSPEC_COSTS) == 36 && all(c -> c[2] > 0, MISSPEC_COSTS)
        @test count_first(Int8[0, 0, 1, 0, -1], :exp) == 2
        @test count_first(Int8[1, 0, 1, 1], :insp) == 2        # no repair at f = 0 at inspections
        @test count_first(Int8[1, 0, 1, 1], :exp) == 0
        @test count_first(Int8[0, 0, -1], :none) == 3           # never calls: corrective
    end

    # cost under truth Y of the three policies of planner X, computed directly
    function cross_direct(sys, sf, X, Y, d, costs; state = false, S = nothing)
        n = ncomponents(sys)
        out = Dict{Symbol,Any}()
        cms = Dict{Any,Any}(); rq = Dict{Any,Any}()
        for M in unique([X, Y])
            cf = closed_forms(lfmo_model(M...), n)
            rq[M] = rout_quantities(sf.s, cf, d)
            cms[M] = CountModel(sf.W, cf, d)
        end
        L(M) = (q = rq[M]; (costs.c_set .+ costs.c_cmp .* q[3] .+ costs.c_sys .* q[2]) ./ q[4])
        rs = rq[X][1]
        LX, LY = L(X), L(Y)
        out[:r_plan] = rs[argmin(LX)]
        out[:ltmc_r] = LY[argmin(LX)]
        out[:opt_r] = minimum(LY)
        _, actx, _ = dinkelbach(g -> count_pass(cms[X], costs, g), minimum(LX))
        out[:policy_plan] = policy_string(actx)
        _, c, l = count_pass(cms[Y], costs, 0.0; forced = f -> actx[f + 1] == 1)
        out[:ltmc_count] = c / l
        out[:opt_count], _, _ = dinkelbach(g -> count_pass(cms[Y], costs, g), minimum(LY))
        if state
            gcx, _, _ = dinkelbach(g -> count_pass(cms[X], costs, g), minimum(LX))
            prex = state_precompute(S, cms[X]); rec = falses(1 << n)
            dinkelbach(g -> state_pass(S, cms[X], prex, costs, g; record = rec), gcx)
            prey = state_precompute(S, cms[Y])
            _, c, l = state_pass(S, cms[Y], prey, costs, 0.0; forced = (x, f) -> rec[x + 1])
            out[:ltmc_state] = c / l
            out[:opt_state], _, _ = dinkelbach(g -> state_pass(S, cms[Y], prey, costs, g), out[:opt_count])
        end
        return out
    end

    @testset "misspecification vs. independent reference (test/reference/misspec_reference.csv)" begin
        header, rows = SimpleDelayed.read_simple_csv(joinpath(@__DIR__, "reference", "misspec_reference.csv"))
        col(name) = findfirst(==(name), header)
        @test length(rows) == 40
        spaces = Dict()
        for r in rows
            sysid = parse(Int, r[col("system")])
            sys = get_system(systems, sysid); sf = read_signature_file(signature_path(sys)); n = ncomponents(sys)
            d = Delay(r[col("delay_type")], parse(Float64, r[col("delay")]))
            ρ, σ = MISSPEC_COSTS[parse(Int, r[col("cost_index")])]
            costs = Costs(n; ratio = ρ, setup = σ)
            X = (r[col("planner")], r[col("beta_planner")]); Y = (r[col("truth")], r[col("beta_truth")])
            state = !isempty(r[col("ltmc_state")])
            S = state ? get!(() -> StateSpace(sys), spaces, sysid) : nothing
            o = cross_direct(sys, sf, X, Y, d, costs; state = state, S = S)
            @test o[:r_plan] == parse(Int, r[col("r_plan")])
            @test o[:policy_plan] == r[col("count_policy_plan")]     # a numerical tie would show here
            for (k, c) in ((:ltmc_r, "ltmc_r"), (:ltmc_count, "ltmc_count"), (:opt_r, "opt_r_true"),
                           (:opt_count, "opt_count_true"))
                @test isapprox(o[k], parse(Float64, r[col(c)]); rtol = 1e-11)
            end
            if state
                @test isapprox(o[:ltmc_state], parse(Float64, r[col("ltmc_state")]); rtol = 1e-11)
                @test isapprox(o[:opt_state], parse(Float64, r[col("opt_state_true")]); rtol = 1e-11)
            end
        end
    end

    @testset "misspecification: group files" begin
        dir = mktempdir()
        cache = Dict()
        groups = misspec_groups()
        for (sysid, kind, val) in ((1, "insp", "0.1"), (2, "exp", "0.3"), (3, "none", "0"))
            g = groups[findfirst(x -> x == (system = sysid, delay_type = kind, delay = val), groups)]
            @test run_misspec_group(g; systems = systems, dir = dir, cache = cache) == :done
            @test run_misspec_group(g; systems = systems, dir = dir, cache = cache) == :skipped
            opt = read_misspec_file(misspec_opt_path(g; dir = dir))
            crs = read_misspec_file(misspec_cross_path(g; dir = dir))
            @test opt.header == MISSPEC_OPT_HEADER && crs.header == MISSPEC_CROSS_HEADER
            @test length(opt.rows) == 31 * 36 && length(crs.rows) == 331 * 36
            @test crs.meta["misspec_version"] == string(MISSPEC_VERSION)
            @test parse(Float64, crs.meta["diagonal_max"]) == 0.0
            @test parse(Float64, crs.meta["excess_min"]) >= -1e-12
            oc(name) = findfirst(==(name), opt.header); cc(name) = findfirst(==(name), crs.header)
            optd = Dict((r[oc("model")], r[oc("beta")], r[oc("ratio")], r[oc("setup")]) => r for r in opt.rows)
            sys = get_system(systems, sysid); sf = read_signature_file(signature_path(sys)); n = ncomponents(sys)
            S = StateSpace(sys)
            d = Delay(kind, parse(Float64, val))
            for r in crs.rows
                o = optd[(r[cc("truth")], r[cc("beta_truth")], r[cc("ratio")], r[cc("setup")])]
                for (cx, co) in (("ltmc_r", "ltmc_best_r"), ("ltmc_count", "ltmc_count"), ("ltmc_state", "ltmc_state"))
                    v = parse(Float64, r[cc(cx)]); gopt = parse(Float64, o[oc(co)])
                    if r[cc("part")] == "C" && cx == "ltmc_state"
                        @test isnan(v)
                        continue
                    end
                    @test v >= gopt * (1 - 1e-12)                      # no policy beats the optimum
                    if (r[cc("planner")], r[cc("beta_planner")]) == (r[cc("truth")], r[cc("beta_truth")])
                        @test r[cc(cx)] == o[oc(co)]                   # diagonal: exactly the optimum
                    end
                end
            end
            # a sample of lines recomputed directly
            for i in 1:97:length(crs.rows)
                r = crs.rows[i]
                X = (r[cc("planner")], r[cc("beta_planner")]); Y = (r[cc("truth")], r[cc("beta_truth")])
                costs = Costs(n; ratio = parse(Float64, r[cc("ratio")]), setup = parse(Float64, r[cc("setup")]))
                st = r[cc("part")] != "C"
                o = cross_direct(sys, sf, X, Y, d, costs; state = st, S = S)
                @test r[cc("ltmc_r")] == repr(o[:ltmc_r])
                @test r[cc("ltmc_count")] == repr(o[:ltmc_count])
                st && @test isapprox(parse(Float64, r[cc("ltmc_state")]), o[:ltmc_state]; rtol = 1e-13)
            end
            # the optima are those of run_optimal_row (the archived output/optimal)
            grid = read_grid()
            for (m, b) in (("Exp", "0"), ("BFR", "0.2"), ("LSh", "0.5"))
                row = grid[findfirst(x -> x.system == sysid && x.model == m && x.beta == b && x.delay_type == kind &&
                                          x.delay == val, grid)]
                odir = mktempdir()
                run_optimal_row(row; systems = systems, dir = odir, state_max_n = 14)
                res = read_optimal_output(row_output_path(row.row_id; dir = odir))
                c(name) = findfirst(==(name), res.header)
                for rr in res.rows
                    o = optd[(m, b, rr[c("ratio")], rr[c("setup")])]
                    @test o[oc("best_r")] == rr[c("best_r")] && o[oc("ltmc_best_r")] == rr[c("ltmc_best_r")]
                    @test o[oc("ltmc_count")] == rr[c("ltmc_count")] && o[oc("count_policy")] == rr[c("count_policy")]
                    @test o[oc("ltmc_state")] == rr[c("ltmc_state")] && o[oc("ltmc_corrective")] == rr[c("ltmc_corrective")]
                end
            end
        end
        # state-based only up to state_max_n
        g = groups[findfirst(x -> x == (system = 1, delay_type = "det", delay = "0.1"), groups)]
        run_misspec_group(g; systems = systems, dir = dir, state_max_n = 4)
        crs = read_misspec_file(misspec_cross_path(g; dir = dir))
        @test crs.meta["state_based"] == "false" && all(r -> r[end] == "NaN", crs.rows)
        p = misspec_cross_path(g; dir = dir)
        write(p, replace(read(p, String), "# misspec_version = $(MISSPEC_VERSION)" => "# misspec_version = 0"))
        @test_throws ErrorException read_misspec_file(p)
    end
end
