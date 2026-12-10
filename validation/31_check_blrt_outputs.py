"""An independent reading of the Mplus TECH14 outputs.

Checks, for every bootstrapped likelihood ratio test of validation/30_blrt.R:
  * the Mplus run read the right number of observations;
  * the values that results/blrt.csv carries (loglikelihood of the k-class
    model, H0 loglikelihood, statistic, p-value, number of successful draws,
    number of draws flagged by the Mplus warning) are the values in the file;
  * the statistic is twice the difference of the two loglikelihoods;
  * both loglikelihoods are those of the same models in the benchmark grid
    (results/grid.csv). Mplus obtains the (k - 1)-class model of TECH14 by a
    separate estimation, and its documentation asks the user to check that
    this model has the loglikelihood of the (k - 1)-class analysis.

Usage, from the repository root: python validation/31_check_blrt_outputs.py [repo = "."]
"""
import csv
import os
import re
import sys

repo = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else ".")
root = os.path.join(repo, "validation", "mplus-9.1.1", "blrt")
results = os.path.join(repo, "validation", "results")
N = {"easy": 700, "moderate": 800, "missing": 800, "varying": 900, "nonnormal": 800, "factor": 1000}
NUM = r"-?\d+\.\d+"
problems = []


def num(text, pattern, cast=float):
    m = re.search(pattern, text)
    return cast(m.group(1)) if m else None


def same(a, b, tol):
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= tol


def value(s):
    return None if s in ("", "NA") else float(s)


grid = {}
for r in csv.DictReader(open(os.path.join(results, "grid.csv"), encoding="utf-8")):
    grid[(r["condition"], r["model"], r["residuals"], int(r["k"]))] = value(r["ll_mplus"])

checked = 0
for r in csv.DictReader(open(os.path.join(results, "blrt.csv"), encoding="utf-8")):
    cond, model, resid, k = r["condition"], r["model"], r["residuals"], int(r["k"])
    name = "%s_%s_k%d_tech14" % (model, resid[:3], k)
    where = "%s/%s" % (cond, name)
    text = open(os.path.join(root, cond, name, name + ".out"), encoding="latin-1").read()
    flat = " ".join(text.split())
    n = num(text, r"Number of observations\s+(\d+)", int)
    if n != N[cond]:
        problems.append("%s: %s observations read, expected %d" % (where, n, N[cond]))
    ll_k = num(text, r"Loglikelihood\s+H0 Value\s+(%s)" % NUM)
    tech = text[text.find("TECHNICAL 14 OUTPUT"):] if "TECHNICAL 14 OUTPUT" in text else ""
    ll_h0 = num(tech, r"H0 Loglikelihood Value\s+(%s)" % NUM)
    stat = num(tech, r"2 Times the Loglikelihood Difference\s+(%s)" % NUM)
    p = num(tech, r"Approximate P-Value\s+(%s)" % NUM)
    draws = num(tech, r"Successful Bootstrap Draws\s+(\d+)", int)
    m = re.search(r"OF THE (\d+) BOOTSTRAP DRAWS, (\d+) DRAWS HAD BOTH A SMALLER LRT VALUE", flat)
    flagged = int(m.group(2)) if m else 0
    for label, in_file, in_csv, tol in (
            ("k-class loglikelihood", ll_k, value(r["ll_k"]), 1e-9),
            ("H0 loglikelihood", ll_h0, value(r["ll_k1_mplus"]), 1e-9),
            ("statistic", stat, value(r["T_mplus"]), 1e-9),
            ("p-value", p, value(r["p_mplus"]), 1e-9),
            ("successful draws", None if draws is None else float(draws), value(r["draws_mplus"]), 1e-9),
            ("flagged draws", float(flagged), value(r["at_risk_mplus"]), 1e-9)):
        checked += 1
        if not same(in_file, in_csv, tol):
            problems.append("%s: %s is %s in the file and %s in blrt.csv" % (where, label, in_file, in_csv))
    if stat is None:
        continue                                   # Mplus gave no test (did not terminate)
    checked += 3
    if abs(stat - 2 * (ll_k - ll_h0)) > 0.0041:    # both loglikelihoods are printed to 3 decimals
        problems.append("%s: statistic %.3f, but 2 x (%.3f - %.3f) = %.3f"
                        % (where, stat, ll_k, ll_h0, 2 * (ll_k - ll_h0)))
    for kk, ll, label in ((k, ll_k, "k-class"), (k - 1, ll_h0, "(k - 1)-class")):
        ref = grid.get((cond, model, resid, kk))
        if ref is None or abs(ref - ll) > 0.0011:
            problems.append("%s: %s loglikelihood %.3f, the grid has %s for the same model"
                            % (where, label, ll, ref))

print("values checked:", checked)
if problems:
    print("%d PROBLEM(S):" % len(problems))
    for line in problems:
        print("  " + line)
    sys.exit(1)
print("All checks passed.")
