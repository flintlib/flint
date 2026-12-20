#!/usr/bin/env python3
r"""
The catalog of gr_tower_profile.py with one context option changed at a
time: how far the defaults are from the best choice for each problem.

    python3 gr_tower_option_sweep.py run DIR [NAME ...]   run the configurations (all, or those named)
    python3 gr_tower_option_sweep.py report DIR [-v]      the table, and with -v the problems behind it

Each configuration is one run of gr_tower_profile.py --engines tca with
GR_TOWER_PROFILE_OPTIONS set, written to DIR/NAME.json. The defaults are
run three times ("default", "default2", "default3") and their median is
the baseline. A configuration is *better* than the defaults on a problem
when it decides it and the defaults do not, or decides it in less than
half the time where the defaults take more than 20 ms; *worse* in the
converse case. (Two runs with the defaults differ by factors of about
0.7 to 1.4 on such problems.)
"""

import collections, json, os, statistics, subprocess, sys

CONFIGS = [
    ("default", ""), ("default2", ""), ("default3", ""),
    # how far numbers are decomposed into simpler generators
    ("log_none", "log_factor=0"), ("log_smooth", "log_factor=1"), ("log_full", "log_factor=3"),
    ("smooth_25", "smooth_limit=25"),
    ("rad_none", "radical_factor=0"), ("rad_smooth", "radical_factor=1"), ("rad_full", "radical_factor=3"),
    ("rad_composite", "composite_radicals=1"), ("split_imaginary", "split_imaginary=1"),
    ("exp_split", "exp_split=1"),
    ("cyc_composite", "cyclotomic_degree_limit=128"),
    ("primitive16", "primitive_degree_limit=16"),
    # other choices
    ("trig_tangent", "trig_form=1"),
    ("express_0", "express_degree_limit=0"),
    ("rationalize_0", "rationalize_limit=0"),
    ("prec_64", "prec_limit=64"), ("prec_1024", "prec_limit=1024"),
    ("factored_den", "factored_denominators=1"),
    ("no_flow", "relation_flow=0"),
    ("dense_form_0", "dense_form_degree_limit=0"),
    # combinations
    ("atoms_min", "log_factor=0,radical_factor=0,cyclotomic_degree_limit=128"),
    ("atoms_smooth", "log_factor=1,radical_factor=1"),
    ("atoms_max", "log_factor=3,radical_factor=3,exp_split=1"),
    ("calcium_like", "composite_radicals=1,cyclotomic_degree_limit=128"),
]
DEFAULTS = ("default", "default2", "default3")
TMIN = 0.02     # seconds: differences of time are not counted below this
FACT = 2.0      # ... nor below this factor
TIMEOUT = 20.0

def run(d, names):
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(d, exist_ok=True)
    for name, opts in CONFIGS:
        if names and name not in names:
            continue
        env = dict(os.environ)
        env["GR_TOWER_PROFILE_OPTIONS"] = opts
        with open(os.path.join(d, name + ".out"), "w") as f:
            subprocess.run([sys.executable, "-u", os.path.join(here, "gr_tower_profile.py"), "--engines", "tca",
                            "--timeout", str(TIMEOUT), "--json", os.path.join(d, name + ".json")],
                           env=env, stdout=f, stderr=subprocess.STDOUT)
        print(name, "[%s]" % opts, open(os.path.join(d, name + ".out")).read().strip().split("\n")[-1], flush=True)

def load(d):
    R = {}
    for name, opts in CONFIGS:
        p = os.path.join(d, name + ".json")
        if os.path.exists(p):
            R[name] = {c["id"]: (c["results"]["tca"]["status"], c["results"]["tca"]["time"] or 0.0, c["category"])
                       for c in json.load(open(p))["cases"]}
    return R

def better(a, b):
    if a[0] == "ok" and b[0] != "ok":
        return True
    if a[0] != "ok":
        return False
    return b[1] > TMIN and a[1] * FACT < b[1]

def report(d, verbose):
    R = load(d)
    base = [R[n] for n in DEFAULTS if n in R]
    D = {}
    for k in base[0]:
        st = [b[k][0] for b in base]
        # (a problem on which the runs with the defaults disagree counts as not decided)
        D[k] = (st[0] if len(set(st)) == 1 else "unstable", statistics.median(b[k][1] for b in base), base[0][k][2])
    ids = list(D)
    names = [n for n, _ in CONFIGS if n in R and n not in DEFAULTS]
    okd = [k for k in ids if D[k][0] == "ok"]
    print("%d problems; defaults (median of %d runs): %d decided, %.1f s" % (len(ids), len(base), len(okd), sum(D[k][1] for k in okd)))
    print()
    print("%-16s %-58s %7s %7s %8s %6s %6s %6s %5s" % ("name", "options", "decided", "time", "defaults", "better", "worse", "gained", "lost"))
    for name in names:
        X = R[name]
        both = [k for k in ids if X[k][0] == "ok" and D[k][0] == "ok"]
        b = [k for k in ids if better(X[k], D[k])]
        w = [k for k in ids if better(D[k], X[k])]
        print("%-16s %-58s %7d %7.1f %8.1f %6d %6d %6d %5d" % (name, dict(CONFIGS)[name], sum(1 for k in ids if X[k][0] == "ok"),
              sum(X[k][1] for k in both), sum(D[k][1] for k in both), len(b), len(w),
              sum(1 for k in ids if X[k][0] == "ok" and D[k][0] != "ok"), sum(1 for k in ids if X[k][0] != "ok" and D[k][0] == "ok")))
        if verbose:
            f = lambda r: ("%.3f" % r[1]) if r[0] == "ok" else r[0]
            print("    better:", ", ".join("%s %s -> %s" % (k, f(D[k]), f(X[k])) for k in b))
            print("    worse: ", ", ".join("%s %s -> %s" % (k, f(D[k]), f(X[k])) for k in w))
    # the best single change for each problem
    single = [n for n in names if "," not in dict(CONFIGS)[n]]
    saved = 0.0; newly = 0; winners = collections.Counter(); n = 0
    for k in ids:
        c = [(R[x][k][1], x) for x in single if better(R[x][k], D[k])]
        if c:
            t, x = min(c); n += 1; winners[x] += 1
            if D[k][0] == "ok": saved += D[k][1] - t
            else: newly += 1
    print()
    print("the best single change for each problem: %d problems better, %d of the %d not decided by the defaults decided, %.1f s of %.1f s saved"
          % (n, newly, len(ids) - len(okd), saved, sum(D[k][1] for k in okd)))
    print("  the changes that are the best somewhere:", ", ".join("%s %d" % x for x in winners.most_common()))
    print("not decided by the defaults:", ", ".join("%s (%s; decided with: %s)" % (k, D[k][0], " ".join(x for x in names if R[x][k][0] == "ok") or "none") for k in ids if D[k][0] != "ok"))

if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("run", "report"):
        print(__doc__)
    elif sys.argv[1] == "run":
        run(sys.argv[2], sys.argv[3:])
    else:
        report(sys.argv[2], "-v" in sys.argv)
