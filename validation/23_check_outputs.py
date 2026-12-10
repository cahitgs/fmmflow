"""An independent reading of the Mplus outputs of the benchmark.

The benchmark reads the Mplus outputs with R code (validation/R/mplus_run.R).
This script reads the same files again with code that shares nothing with
it, and checks three things.

1. Each Mplus run is a valid one: it read the right number of observations,
   the estimation terminated normally (or the output says that it did not),
   and the fit statistics that Mplus prints agree with each other: AIC, BIC
   and the sample-size adjusted BIC are recomputed from the printed
   loglikelihood, number of free parameters and number of observations.
2. The R reader extracted exactly what is in the files: loglikelihood, number
   of parameters, scaling correction factor, information criteria, entropy,
   class proportions, the warnings, and every row of MODEL RESULTS (estimate,
   standard error, ratio) are compared with the dump written by
   22_dump_parsed_outputs.R.
3. The table of the benchmark (results/grid.csv) carries the values of the
   files it claims to describe.

Usage, from the repository root (after 22_dump_parsed_outputs.R):
    python validation/23_check_outputs.py [repo = "."] [results dir]
The second argument names another directory holding the three CSV files that
are compared (default: validation/results); it exists so that the check can
itself be tested on copies with deliberate faults. Exit status 0 if every
check passes.
"""
import csv
import glob
import math
import os
import re
import sys

repo = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else ".")
root = os.path.join(repo, "validation", "mplus-9.1.1")
results = (os.path.abspath(sys.argv[2]) if len(sys.argv) > 2
           else os.path.join(repo, "validation", "results"))
CONDITIONS = {"easy": 700, "moderate": 800, "missing": 800, "varying": 900,
              "nonnormal": 800, "factor": 1000}
NUM = r"-?\d+\.\d+"
problems = []


def note(kind, where, text):
    problems.append((kind, where, text))


def first(pattern, text, cast=float, flags=0):
    m = re.search(pattern, text, flags)
    return cast(m.group(1)) if m else None


def read_output(path):
    text = open(path, encoding="latin-1").read()
    flat = " ".join(text.split())
    out = {
        "n": first(r"Number of observations\s+(\d+)", text, int),
        "normal": "THE MODEL ESTIMATION TERMINATED NORMALLY" in flat,
        "not_terminated": "DID NOT TERMINATE NORMALLY" in flat,
        "npar": first(r"Number of Free Parameters\s+(\d+)", text, int),
        "ll": first(r"Loglikelihood\s+H0 Value\s+(%s)" % NUM, text),
        "scaling": first(r"H0 Scaling Correction Factor\s+(%s)" % NUM, text),
        "aic": first(r"Akaike \(AIC\)\s+(%s)" % NUM, text),
        "bic": first(r"Bayesian \(BIC\)\s+(%s)" % NUM, text),
        "abic": first(r"Sample-Size Adjusted BIC\s+(%s)" % NUM, text),
        "entropy": first(r"\n\s+Entropy\s+(%s)" % NUM, text),
        "replicated": True if "THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED" in flat
        else (False if "WAS NOT REPLICATED" in flat else None),
        "npd": "NOT POSITIVE DEFINITE" in flat,
        # the warning about the standard errors, not the one about an
        # unreplicated loglikelihood ("THE SOLUTION MAY NOT BE TRUSTWORTHY")
        "se_warning": ("STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES MAY NOT BE TRUSTWORTHY" in flat
                       or "STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES COULD NOT BE COMPUTED" in flat),
        "fixed": "FIXED TO AVOID SINGULARITY" in flat,
        "input_error": "*** ERROR" in flat,
    }
    # class proportions based on the estimated model
    props = []
    m = re.search(r"BASED ON THE ESTIMATED MODEL(.*?)(?:BASED ON ESTIMATED POSTERIOR|\Z)",
                  text, re.S)
    if m:
        for line in m.group(1).splitlines():
            row = re.fullmatch(r"\s+(\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*", line)
            if row:
                props.append(float(row.group(3)))
    out["props"] = props
    # final-stage loglikelihoods of the random starts
    finals = []
    m = re.search(r"Final stage loglikelihood values at local maxima(.*?)MODEL FIT INFORMATION",
                  text, re.S)
    if m:
        for line in m.group(1).splitlines():
            row = re.fullmatch(r"\s+(-?\d+\.\d{3})\s+(unperturbed|\d+)\s+\d+\s*", line)
            if row:
                finals.append(float(row.group(1)))
    out["finals"] = finals
    # MODEL RESULTS, row by row
    rows = []
    m = re.search(r"\nMODEL RESULTS(.*?)\nQUALITY OF NUMERICAL RESULTS", text, re.S)
    if m:
        cls, section = None, None
        for line in m.group(1).splitlines():
            head = re.match(r"Latent Class (\d+)", line)
            if head:
                cls = int(head.group(1))
            elif line.startswith("Categorical Latent Variables"):
                cls = 0
            elif re.match(r" [A-Za-z]", line):
                section = line.strip()
                if section.endswith(" BY"):
                    section = "BY"
            else:
                cells = line.split()
                if len(cells) == 5 and all(re.fullmatch(r"-?\d*\.\d+", c) for c in cells[1:]):
                    rows.append((cls, section, cells[0], float(cells[1]), float(cells[2]),
                                 float(cells[3])))
    out["rows"] = rows
    out["has_results"] = m is not None
    return out


def close(a, b, tol):
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= tol


files = []
for cond in CONDITIONS:
    files += sorted(glob.glob(os.path.join(root, cond, "*", "*.out")))
if not files:
    sys.exit("no Mplus outputs found under " + root)
parsed = {os.path.relpath(f, root).replace(os.sep, "/"): read_output(f) for f in files}

# ---- 1. validity of every run ---------------------------------------------------
n_terminated = n_not = 0
for name, p in parsed.items():
    cond = name.split("/")[0]
    if p["n"] != CONDITIONS[cond]:
        note("run", name, "observations read: %s, expected %d" % (p["n"], CONDITIONS[cond]))
    if p["input_error"]:
        note("run", name, "the output reports an input error")
    if p["normal"] == p["not_terminated"]:
        note("run", name, "neither or both of 'terminated normally' and 'did not terminate'")
    n_terminated += p["normal"]
    n_not += p["not_terminated"]
    if p["ll"] is None:
        if p["normal"]:
            note("run", name, "terminated normally but no loglikelihood printed")
        continue
    k, n, ll = p["npar"], p["n"], p["ll"]
    # the loglikelihood is printed to three decimals: -2LL is known to +-0.001
    for label, printed, value in (
            ("AIC", p["aic"], -2 * ll + 2 * k),
            ("BIC", p["bic"], -2 * ll + k * math.log(n)),
            ("aBIC", p["abic"], -2 * ll + k * math.log((n + 2) / 24.0))):
        if printed is None or abs(printed - value) > 0.0021:
            note("fit", name, "%s printed %s, recomputed %.3f" % (label, printed, value))
    if p["props"] and abs(sum(p["props"]) - 1) > 2e-5 * len(p["props"]):
        note("fit", name, "class proportions sum to %.5f" % sum(p["props"]))
    if p["finals"] and abs(max(p["finals"]) - ll) > 0.0011:
        note("fit", name, "best final-stage loglikelihood %.3f differs from H0 value %.3f"
             % (max(p["finals"]), ll))

# ---- 2. the R reader against this one ------------------------------------------
def truth(s):
    return {"TRUE": True, "FALSE": False}.get(s, None)


def number(s):
    return None if s in ("", "NA") else float(s)


scalar_file = os.path.join(results, "mplus_parsed_scalars.csv")
param_file = os.path.join(results, "mplus_parsed_parameters.csv")
compared_scalars = compared_rows = 0
if not (os.path.exists(scalar_file) and os.path.exists(param_file)):
    note("setup", "-", "run validation/22_dump_parsed_outputs.R first")
else:
    seen = set()
    for r in csv.DictReader(open(scalar_file, encoding="utf-8")):
        name = r["file"]
        seen.add(name)
        p = parsed.get(name)
        if p is None:
            note("reader", name, "in the R dump but not found by this script")
            continue
        for key, mine in (("ll", p["ll"]), ("npar", p["npar"]), ("scaling", p["scaling"]),
                          ("aic", p["aic"]), ("bic", p["bic"]), ("abic", p["abic"]),
                          ("entropy", p["entropy"])):
            compared_scalars += 1
            if not close(number(r[key]), None if mine is None else float(mine), 1e-9):
                note("reader", name, "%s: R %s, here %s" % (key, r[key], mine))
        r_props = [float(v) for v in r["props"].split()] if r["props"].strip() else []
        compared_scalars += 1
        if len(r_props) != len(p["props"]) or any(abs(a - b) > 1e-9 for a, b in zip(r_props, p["props"])):
            note("reader", name, "class proportions: R %s, here %s" % (r_props, p["props"]))
        for key, mine in (("replicated", p["replicated"]), ("not_terminated", p["not_terminated"]),
                          ("npd", p["npd"]), ("se_warning", p["se_warning"]),
                          ("fixed_to_avoid_singularity", p["fixed"]),
                          ("input_error", p["input_error"])):
            compared_scalars += 1
            if truth(r[key]) != mine:
                note("reader", name, "%s: R %s, here %s" % (key, r[key], mine))
        compared_scalars += 2
        if int(r["n_final_ll"]) != len(p["finals"]):
            note("reader", name, "final-stage loglikelihoods: R %s, here %d"
                 % (r["n_final_ll"], len(p["finals"])))
        best = sum(1 for v in p["finals"] if abs(v - max(p["finals"])) < 5e-4) if p["finals"] else None
        if (number(r["n_best"]) if r["n_best"] not in ("", "NA") else None) != best:
            note("reader", name, "starts at the best loglikelihood: R %s, here %s" % (r["n_best"], best))
        negative = any(est < 0 for (_, section, _, est, _, _) in p["rows"]
                       if section in ("Variances", "Residual Variances"))
        compared_scalars += 1
        if truth(r["negative_variance"]) != negative:
            note("reader", name, "negative variance: R %s, here %s" % (r["negative_variance"], negative))
    for name in parsed:
        if name not in seen:
            note("reader", name, "found by this script but missing from the R dump")
    by_file = {}
    for r in csv.DictReader(open(param_file, encoding="utf-8")):
        by_file.setdefault(r["file"], []).append(r)
    for name, p in parsed.items():
        r_rows = by_file.get(name, [])
        if len(r_rows) != len(p["rows"]):
            note("reader", name, "MODEL RESULTS rows: R %d, here %d" % (len(r_rows), len(p["rows"])))
            continue
        for r, (cls, section, param, est, se, z) in zip(r_rows, p["rows"]):
            compared_rows += 1
            same = (int(r["class"]) == cls and r["section"] == section and r["param"] == param
                    and float(r["est"]) == est and float(r["se"]) == se and float(r["z"]) == z)
            if not same:
                note("reader", name, "row %s: R %s, here %s"
                     % (r["row"], (r["class"], r["section"], r["param"], r["est"], r["se"], r["z"]),
                        (cls, section, param, est, se, z)))

# ---- 3. the benchmark table against the files -----------------------------------
grid_file = os.path.join(results, "grid.csv")
compared_grid = 0
if os.path.exists(grid_file):
    for r in csv.DictReader(open(grid_file, encoding="utf-8")):
        stem = "%s_%s_k%s" % (r["model"], r["residuals"][:3], r["k"])
        for est, column in (("mlr", "ll_mplus"), ("ml", "ll_mplus_ml")):
            name = "%s/%s_%s/%s_%s.out" % (r["condition"], stem, est, stem, est)
            p = parsed.get(name)
            if p is None:
                note("table", name, "no output file for a row of grid.csv")
                continue
            compared_grid += 1
            if not close(number(r[column]), p["ll"], 1e-9):
                note("table", name, "%s in grid.csv is %s, the file has %s" % (column, r[column], p["ll"]))
        p = parsed.get("%s/%s_mlr/%s_mlr.out" % (r["condition"], stem, stem))
        if p is not None:
            compared_grid += 1
            if not close(number(r["npar_mplus"]), None if p["npar"] is None else float(p["npar"]), 1e-9):
                note("table", stem, "npar_mplus in grid.csv is %s, the file has %s" % (r["npar_mplus"], p["npar"]))
else:
    note("setup", "-", "results/grid.csv not found")

print("Mplus outputs read: %d (terminated normally: %d, did not terminate: %d)"
      % (len(parsed), n_terminated, n_not))
print("rows of MODEL RESULTS read: %d" % sum(len(p["rows"]) for p in parsed.values()))
print("compared with the R reader: %d scalar values, %d parameter rows" % (compared_scalars, compared_rows))
print("compared with results/grid.csv: %d values" % compared_grid)
if problems:
    print("\n%d PROBLEM(S):" % len(problems))
    for kind, where, text in problems:
        print("  [%s] %s: %s" % (kind, where, text))
    sys.exit(1)
print("\nAll checks passed.")
