"""Compare the archived results of the paper with the independent reference values.

Not used by the Julia code. It reads the row files of `output/ltmc` and `output/optimal`
of the results archive `Simple-delayed-v1.0.0-results.tar.gz` (Zenodo) and reports:

  * the largest engine checks recorded in the headers of all row files
    (`engine_check_prob`: absolute, probabilities; `engine_check_rel`: relative,
    expectations), i.e. the agreement between the closed forms and the chain engine;
  * the agreement of the archived r-out-of-n quantities with
    `test/reference/ltmc_reference.csv` (closed forms in mpmath, 80 digits);
  * the agreement of the archived best r-out-of-n, optimal count-based and optimal
    state-based costs, best triggers and count-based policies with
    `test/reference/optimal_reference.csv` (independent mpmath implementation).

All reference cases are cells of the experiment grid (`data/grid.csv`), so they are
compared with the archived values of the same configuration and cost pair.
Section "Verification" of appendix app:setup of the paper quotes these numbers.

Usage (from the repository root; needs only the Python standard library):
    tar xzf Simple-delayed-v1.0.0-results.tar.gz -C /tmp
    python3 test/reference/compare_archive.py /tmp/Simple-delayed-v1.0.0-results
The argument is the folder that contains `output/ltmc` and `output/optimal`
(default: the repository root, if the archived `output/` was copied there).
"""
import csv, glob, os, sys
from fractions import Fraction

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", ".."))
REF = os.path.join(ROOT, "test", "reference")
ARCH = sys.argv[1] if len(sys.argv) > 1 else ROOT

def key_of(r):
    return (int(r["system"]), r["model"], float(r["beta"]), r["delay_type"], float(r["delay"]))

grid = {key_of(r): int(r["row_id"]) for r in csv.DictReader(open(os.path.join(ROOT, "data", "grid.csv")))}

def read_row_file(path):
    header, lines = {}, []
    for line in open(path):
        if line.startswith("#"):
            if "=" in line:
                k, v = line[1:].split("=", 1)
                header[k.strip()] = v.strip()
        else:
            lines.append(line)
    return header, list(csv.DictReader(lines))

def read_reference(name):
    return list(csv.DictReader(l for l in open(os.path.join(REF, name)) if not l.startswith("#")))

def rel_diff(a, b):
    a, b = float(a), float(b)
    return abs(a - b) if abs(b) < 1e-12 else abs(a - b) / abs(b)

cache = {}
def archived(kind, key):
    rid = grid[key]
    if (kind, rid) not in cache:
        cache[(kind, rid)] = read_row_file(os.path.join(ARCH, "output", kind, f"row_{rid:05d}.csv"))[1]
    return cache[(kind, rid)]

def main():
    print(f"# compare_archive.py; archive folder: {os.path.basename(os.path.normpath(ARCH))}")

    # 1. engine checks in the headers of all row files
    for kind in ("ltmc", "optimal"):
        files = sorted(glob.glob(os.path.join(ARCH, "output", kind, "row_*.csv")))
        mp = mr = 0.0
        missing = 0
        for f in files:
            h, _ = read_row_file(f)
            if "engine_check_prob" not in h:
                missing += 1
                continue
            mp = max(mp, float(h["engine_check_prob"]))
            mr = max(mr, float(h["engine_check_rel"]))
        print(f"{kind}: {len(files)} row files, without engine check {missing}, "
              f"max engine_check_prob {mp!r}, max engine_check_rel {mr!r}")

    # 2. r-out-of-n quantities vs ltmc_reference.csv
    worst, nvals, missing, groups = 0.0, 0, 0, set()
    for r in read_reference("ltmc_reference.csv"):
        key = key_of(r)
        groups.add(key)
        m = [x for x in archived("ltmc", key) if int(x["r"]) == int(r["r"])]
        if not m:
            missing += 1
            continue
        for q in ("p_fail", "e_nfail", "e_trep"):
            worst = max(worst, rel_diff(m[0][q], r[q]))
            nvals += 1
    print(f"ltmc_reference.csv: {len(groups)} configurations, {nvals} values, missing triggers {missing}, "
          f"max relative difference {worst:.3g}")

    # 3. optimal policies vs optimal_reference.csv
    worst = {"ltmc_best_r": 0.0, "ltmc_count": 0.0, "ltmc_state": 0.0}
    n = same_r = same_policy = missing = 0
    systems = set()
    for r in read_reference("optimal_reference.csv"):
        key = key_of(r)
        ratio, setup = float(Fraction(r["ratio"])), float(Fraction(r["setup"]))
        m = [x for x in archived("optimal", key)
             if abs(float(x["ratio"]) - ratio) < 1e-12 and abs(float(x["setup"]) - setup) < 1e-12]
        if len(m) != 1:
            missing += 1
            continue
        m = m[0]
        n += 1
        systems.add(key[0])
        same_r += m["best_r"] == r["best_r"]
        same_policy += m["count_policy"] == r["count_policy"]
        for q in worst:
            worst[q] = max(worst[q], rel_diff(m[q], r[q]))
    print(f"optimal_reference.csv: {n} cases (systems {sorted(systems)}), missing {missing}, "
          f"same best r {same_r}, same count-based policy {same_policy}, max relative difference "
          + ", ".join(f"{k} {v:.3g}" for k, v in worst.items()))

if __name__ == "__main__":
    main()
