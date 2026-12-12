"""Independent reference values for the cross-evaluations of src/misspecification.jl.

Not used by the Julia code. It produces `test/reference/misspec_reference.csv`, which
`test/runtests.jl` compares with the Julia code. It reuses the mpmath implementation of
optimal_reference.py (closed forms of the paper, Dinkelbach, count- and state-based passes
written from the paper, state sums enumerated directly), which shares no code with the
Julia package.

For a seeded random sample of cells (system, delay, cost pair, planner model X, true
model Y) it computes, in mpmath:
  * the best trigger r_X under X and its long-term mean cost under Y, L_Y(r_X);
  * the optimal count-based policy of X (action at every reachable count) and its cost
    under Y (forced pass);
  * for small systems, the optimal state-based policy of X and its cost under Y;
  * the optima under Y of the three classes.

With --mc it also simulates the actual networks under the true model with the
planner's policy, for the two cases of MC_CASES, and prints the simulated cost rates of
the planner's policy and of the true optimum with their standard errors.

Usage (from the repository root; needs mpmath):
    python3 test/reference/misspec_reference.py          # writes the CSV
    python3 test/reference/misspec_reference.py --mc     # only the Monte Carlo checks
"""
import csv, os, random, sys
from mpmath import mp, mpf

sys.path.insert(0, os.path.dirname(__file__))
import ltmc_reference as R
import optimal_reference as O

mp.dps = 40
ROOT = R.ROOT

MODELS = ["LFMO-C", "LFMO-G", "LFMO-IG", "LFMO-S", "BFR", "LSh"]
BETAS = ["0.01", "0.05", "0.1", "0.2", "0.5"]
DELAYS = [("none", "0")] + [(k, v) for k in ("exp", "det", "insp") for v in ("0.01", "0.03", "0.1", "0.3", "1")]
RATIOS = [(1, 10), (1, 5), (1, 2), (2, 3), (1, 1), (4, 3), (2, 1), (4, 1), (10, 1)]
SETUPS = ["0.05", "0.1", "0.2", "0.5"]
COSTS = [(r, s) for r in RATIOS for s in SETUPS]          # MISSPEC_COSTS order, ip = 1..36

class Costs(O.Costs):
    def __init__(self, n, ratio, sigma):
        O.Costs.__init__(self, n, 1, sigma)
        self.rho = mpf(ratio[0]) / ratio[1]
        self.ccmp = self.rho * self.csys / n

_cache = {}
def tables(sysm, model, beta, dtype, d):
    key = (sysm.id, model, beta, dtype, d)
    if key not in _cache:
        Psi = R.psi_fun(model, R.calibrate(model, beta))
        _cache[key] = (Psi, O.Tables(Psi, sysm.n, dtype, d))
    return _cache[key]

_spaces = {}
def space(sysm):
    if sysm.id not in _spaces:
        _spaces[sysm.id] = O.StateSpace(sysm)
    return _spaces[sysm.id]

def optimum(sysm, model, beta, dtype, d, costs, state):
    Psi, T = tables(sysm, model, beta, dtype, d)
    r, gr, _ = O.best_r(sysm, Psi, dtype, d, costs)
    gc, actc, _ = O.dinkelbach(lambda g: O.count_pass(sysm, T, costs, g), gr)
    gs, acts = None, None
    if state:
        S = space(sysm)
        gs, acts, _ = O.dinkelbach(lambda g: O.state_pass(S, T, costs, g), gc)
    return dict(r=r, gr=gr, gc=gc, actc=actc, gs=gs, acts=acts, Psi=Psi, T=T)

def cross(sysm, X, Y, dtype, d, costs, state):
    """Cost under Y of the policies of X (three classes) and the optima under Y."""
    ox = optimum(sysm, *X, dtype, d, costs, state)
    oy = optimum(sysm, *Y, dtype, d, costs, state)
    pf, en, et = R.policy_closed(sysm.s, oy["Psi"], sysm.n, ox["r"], dtype, mpf(d))
    lr = (costs.cset + costs.ccmp * en + costs.csys * pf) / et
    _, c, l = O.count_pass(sysm, oy["T"], costs, 0, forced=lambda f: ox["actc"].get(f, False))
    lc = c / l
    ls = None
    if state:
        _, c, l = O.state_pass(space(sysm), oy["T"], costs, 0, forced=lambda x, f: ox["acts"].get(x, False))
        ls = c / l
    return ox, oy, lr, lc, ls

def sample_cases(N=40, seed=20261210):
    rng = random.Random(seed)
    cases = []
    for k in range(N):
        sid = rng.choice([1, 2, 3, 4]) if k < 30 else rng.choice([5, 9, 10])   # state-based for n <= 9
        dtype, d = rng.choice(DELAYS)
        ip = rng.randrange(36)
        part = rng.choice("ABC")
        if part == "A":
            X, Y = ("Exp", "0"), (rng.choice(MODELS), rng.choice(BETAS))
        elif part == "B":
            b = rng.choice(BETAS); X, Y = (rng.choice(MODELS), b), (rng.choice(MODELS), b)
        else:
            m = rng.choice(MODELS); bx, by = rng.sample(BETAS, 2); X, Y = (m, bx), (m, by)
        cases.append((sid, dtype, d, ip, part, X, Y))
    return cases

# (system, delay type, delay, cost index 0..35, planner X, true Y, class): the cells with the largest
# excess cost among the systems with n <= 9 in the production run, for parts A and B
MC_CASES = [
    (3, "none", "0", 4, ("Exp", "0"), ("BFR", "0.2"), "count"),        # (A), count-based: 18.05%
    (3, "det", "0.01", 0, ("Exp", "0"), ("BFR", "0.2"), "state"),      # (A), state-based: 20.52%
    (3, "insp", "0.01", 0, ("BFR", "0.2"), ("LSh", "0.2"), "state"),   # (B), state-based: 40.37%
]

def main():
    if "--mc" in sys.argv:
        return monte_carlo()
    out = os.path.join(ROOT, "test", "reference", "misspec_reference.csv")
    rows = []
    for (sid, dtype, d, ip, part, X, Y) in sample_cases():
        sysm = O.System(sid)
        state = sysm.n <= 9
        costs = Costs(sysm.n, COSTS[ip][0], COSTS[ip][1])
        ox, oy, lr, lc, ls = cross(sysm, X, Y, dtype, d, costs, state)
        assert lr >= oy["gr"] * (1 - mpf(10) ** -25) and lc >= oy["gc"] * (1 - mpf(10) ** -25)
        rows.append([sid, dtype, d, ip + 1, part, X[0], X[1], Y[0], Y[1], ox["r"], O.policy_string(sysm, ox["actc"]),
                     mp.nstr(lr, 17), mp.nstr(lc, 17), "" if ls is None else mp.nstr(ls, 17),
                     oy["r"], mp.nstr(oy["gr"], 17), mp.nstr(oy["gc"], 17),
                     "" if oy["gs"] is None else mp.nstr(oy["gs"], 17)])
        print(rows[-1], flush=True)
    with open(out, "w") as fh:
        fh.write("# Cross-evaluations (planner X, true Y) by an independent mpmath implementation; see misspec_reference.py.\n")
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["system", "delay_type", "delay", "cost_index", "part", "planner", "beta_planner", "truth",
                    "beta_truth", "r_plan", "count_policy_plan", "ltmc_r", "ltmc_count", "ltmc_state",
                    "best_r_true", "opt_r_true", "opt_count_true", "opt_state_true"])
        w.writerows(rows)
    print("wrote", out)

def monte_carlo(cycles=400000):
    for (sid, dtype, d, ip, X, Y, cls) in MC_CASES:
        sysm = O.System(sid)
        state = cls == "state"
        costs = Costs(sysm.n, COSTS[ip][0], COSTS[ip][1])
        ox, oy, lr, lc, ls = cross(sysm, X, Y, dtype, d, costs, state)
        if cls == "r":
            dec = lambda pol: (lambda x, f: f >= pol)
            plan, opt, gp, go = ox["r"], oy["r"], lr, oy["gr"]
        elif cls == "count":
            dec = lambda pol: (lambda x, f: pol.get(f, False))
            plan, opt, gp, go = ox["actc"], oy["actc"], lc, oy["gc"]
        else:
            dec = lambda pol: (lambda x, f: pol.get(x, False))
            plan, opt, gp, go = ox["acts"], oy["acts"], ls, oy["gs"]
        sp, sep = O.simulate(sysm, oy["Psi"], dtype, d, costs, dec(plan), cycles, seed=11)
        so, seo = O.simulate(sysm, oy["Psi"], dtype, d, costs, dec(opt), cycles, seed=12)
        print(f"{(sid, dtype, d, ip + 1, X, Y, cls)}: planner's policy under truth computed {float(gp):.6f} "
              f"simulated {sp:.6f} (SE {sep:.6f}, z = {abs(float(gp) - sp) / sep:.2f}); true optimum computed "
              f"{float(go):.6f} simulated {so:.6f} (SE {seo:.6f}, z = {abs(float(go) - so) / seo:.2f}); "
              f"excess computed {float(gp / go - 1):.4%}, simulated {sp / so - 1:.4%}", flush=True)

if __name__ == "__main__":
    main()
