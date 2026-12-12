# Cost of setting the repair policy with the wrong failure model, for one chunk of the
# 320 groups (system, delay) of src/misspecification.jl.
#
# Usage (from the repository root):
#   julia --project=. scripts/run_misspecification.jl CHUNK NCHUNKS [options]
#
# Options:
#   --state-max-n=K  cross-evaluate state-based policies for systems with n <= K
#                    (default MISSPEC_STATE_MAX_N = 22)
#   --min-n=K        only groups whose system has n >= K
#   --max-n=K        only groups whose system has n <= K
#   --systems=a,b,.. only these systems
#   --groups=a:b     only groups a..b in the order of misspec_groups() (1..320; pilots)
#   --out=DIR        write to DIR (relative to the repository root) instead of output/misspec
#   --verbose        print the time of every state-based optimum
#
# Chunk i (1-based) owns the selected groups with (position - 1) mod NCHUNKS == i - 1.
# Keep NCHUNKS and the selection options fixed between submissions; finished groups
# (cross file present) are skipped. The computations are deterministic.

using SimpleDelayed

function main(args)
    positional = filter(a -> !startswith(a, "--"), args)
    length(positional) == 2 || error("usage: run_misspecification.jl CHUNK NCHUNKS [options]")
    chunk, nchunks = parse.(Int, positional)
    1 <= chunk <= nchunks || error("chunk $(chunk) is outside 1..$(nchunks)")
    state_max_n = MISSPEC_STATE_MAX_N; min_n = 0; max_n = typemax(Int); dir = MISSPEC_DIR
    sysset = nothing; grange = 1:typemax(Int); verbose = false
    for a in args
        startswith(a, "--") || continue
        key, val = occursin('=', a) ? split(a[3:end], '='; limit = 2) : (a[3:end], "")
        if key == "state-max-n"
            state_max_n = parse(Int, val)
        elseif key == "min-n"
            min_n = parse(Int, val)
        elseif key == "max-n"
            max_n = parse(Int, val)
        elseif key == "systems"
            sysset = Set(parse.(Int, split(val, ',')))
        elseif key == "groups"
            lo, hi = parse.(Int, split(val, ':'))
            grange = lo:hi
        elseif key == "out"
            isempty(val) && error("--out needs a directory")
            dir = abspath(val)
        elseif key == "verbose"
            verbose = true
        else
            error("unknown option $(a)")
        end
    end

    systems = load_systems()
    nof = Dict(s.id => ncomponents(s) for s in systems)
    selected = [g for (i, g) in enumerate(misspec_groups()) if i in grange && min_n <= nof[g.system] <= max_n &&
                (sysset === nothing || g.system in sysset)]
    mine = [g for (pos, g) in enumerate(selected) if (pos - 1) % nchunks == chunk - 1]
    todo = count(g -> !isfile(misspec_cross_path(g; dir = dir)), mine)
    mkpath(dir)
    println("chunk $(chunk)/$(nchunks): $(length(mine)) of $(length(selected)) selected groups ($(todo) to do); ",
            "state-based for n <= $(state_max_n); output in $(dir); misspec_version $(MISSPEC_VERSION)")
    flush(stdout)
    cache = Dict()
    done = skipped = failed = 0
    t0 = time()
    for g in mine
        t1 = time()
        try
            status = run_misspec_group(g; systems = systems, dir = dir, state_max_n = state_max_n,
                                       cache = cache, verbose = verbose)
            if status == :done
                done += 1
                println("[done] group $(g) (n = $(nof[g.system])): $(round(time() - t1; digits = 1)) s, ",
                        "maxrss $(round(Sys.maxrss() / 2^30; digits = 2)) GB")
            else
                skipped += 1
            end
        catch err
            failed += 1
            println("[fail] group $(g): ", sprint(showerror, err))
        end
        flush(stdout)
    end
    println("chunk $(chunk)/$(nchunks): done $(done), skipped $(skipped), failed $(failed), ",
            round(time() - t0; digits = 1), " s, maxrss $(round(Sys.maxrss() / 2^30; digits = 2)) GB")
    failed == 0 || exit(1)
end

main(ARGS)
