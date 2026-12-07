"""Table 3 of the report: the sensitivity runs under the year-by-year threshold.

    python3 post/sens_table.py

Run post/summarize.py on each folder first (post/make_tables.sh does both). Reads each folder's
main_table.csv (OPT, summed over study years) and bz_draws_all.csv (one row per BZ draw) and writes
results/sensitivity_ty.csv, Delta W in $M summed over the study years.
"""
import os
import pandas as pd

CASES = [  # (case, folder)
    ("base (phi=1, beta=0.7)", "results/full_s2_ty"),
    ("phi=0.5", "results/full_s2_ty_bat0.5"),
    ("phi=0", "results/full_s2_ty_bat0"),
    ("beta=0.5", "results/full_s2_ty_beta0.5"),
    ("beta=0.3", "results/full_s2_ty_beta0.3"),
    ("C=0.2M/MW-yr", "results/full_s2_ty_C2e5"),
    ("C=0.5M/MW-yr", "results/full_s2_ty_C5e5"),
    ("C=1M/MW-yr", "results/full_s2_ty_C1e6"),
]
nan = float("nan")
rows = []
for case, d in CASES:
    mt = os.path.join(d, "main_table.csv")
    if not os.path.exists(mt):
        print(f"{d}: no main_table.csv, run post/summarize.py on it first"); continue
    m = pd.read_csv(mt)
    tot = m.groupby("model").dW_M.agg(lambda x: x.sum(min_count=len(x)))
    bzf = os.path.join(d, "bz_draws_all.csv")
    g = pd.read_csv(bzf) if os.path.exists(bzf) else None
    r = dict(case=case, folder=d,
             BZ_draws=len(g) if g is not None else 0,
             BZ_min_dW_M=g.dW_M.min() if g is not None else nan,
             BZ_max_dW_M=g.dW_M.max() if g is not None else nan,
             OPT_i_dW_M=tot.get("OPT_i", nan), OPT_ii_dW_M=tot.get("OPT_ii", nan), OPT_iii_dW_M=tot.get("OPT_iii", nan))
    r["OPT_ii_minus_best_BZ_M"] = r["OPT_ii_dW_M"] - r["BZ_max_dW_M"]
    rows.append(r)
t = pd.DataFrame(rows)
t.to_csv("results/sensitivity_ty.csv", index=False)
print(t.round(1).to_string(index=False))
print("\nwrote results/sensitivity_ty.csv")
