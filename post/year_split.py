"""Year-by-year numbers that Section 5's main-result paragraphs quote.

    python3 post/year_split.py results/full_s2_ty

Run post/summarize.py on the folder first (it writes main_table.csv, used here for OPT (ii) and W0).
Prints, from every evaluated BZ draw,
  the share of the OPT (ii) - BZ gap in each study year, for the lowest and highest draw
  per year, the mean number of loads the threshold sets to zero and the GW it removes
  per year, the range of BZ firm GW, and the range of curtailable GW served on average
and writes them to <folder>/year_split.csv (gap shares) and <folder>/bz_by_year.csv (per-year BZ stats).
"""
import os, sys
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from summarize import draws_per_year

d = sys.argv[1] if len(sys.argv) > 1 else "results/full_s2_ty"
m = pd.read_csv(os.path.join(d, "main_table.csv"))
opt = m[m.model == "OPT_ii"].set_index("year").dW_M
w0 = m[m.model == "BASE"].set_index("year").welfare_M
if w0.isna().all():
    w0 = pd.read_csv("results/full_s2/main_table.csv").query("model == 'BASE'").set_index("year").welfare_M

b = draws_per_year(d, warn=True).copy()
b["dW_M"] = b.welfare_M - b.year.map(w0)
tot = b.groupby("draw").dW_M.sum()
print(f"{d}: {tot.notna().sum()} evaluated draws, dW {tot.min():,.1f} to {tot.max():,.1f} $M, "
      f"median {tot.median():,.1f}")

rows = []
for name, k in (("lowest", tot.idxmin()), ("highest", tot.idxmax())):
    x = b[b.draw == k].set_index("year").dW_M
    gap = opt - x
    share = (100 * gap / gap.sum()).round(0)
    print(f"\n{name} draw (draw {k}), gap to OPT (ii) {gap.sum():,.1f} $M")
    print("  share of gap by year [%]: " + ", ".join(f"{y} {s:.0f}" for y, s in share.items()))
    for y in gap.index:
        rows.append(dict(draw_kind=name, draw=k, year=y, gap_M=gap[y], share_pct=100 * gap[y] / gap.sum()))
pd.DataFrame(rows).to_csv(os.path.join(d, "year_split.csv"), index=False)

print("\nper year, over draws:")
g = b.groupby("year").agg(zeroed_mean=("n_zeroed_by_threshold", "mean"),
                          removed_GW_mean=("removed_by_threshold_GW", "mean"),
                          firm_GW_min=("firm_GW", "min"), firm_GW_max=("firm_GW", "max"),
                          curt_GW_min=("curt_served_avg_GW", "min"), curt_GW_max=("curt_served_avg_GW", "max"))
print(g.round(2).to_string())
g.to_csv(os.path.join(d, "bz_by_year.csv"))
print(f"\nwrote {d}/year_split.csv and {d}/bz_by_year.csv")
