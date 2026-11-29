"""Combine the results of one or more runs into the report's tables and figure.

    python3 post/summarize.py results/full_s2 [results/full_s2_bat0.5 results/full_s2_bat0 ...] [--base-from DIR]

--base-from DIR takes BASE (W0) from DIR for any folder whose own BASE is missing or NaN. BASE builds no upgrades,
so the upgrade-cost runs (results/full_s2_C*) compute exactly the main study's W0.

For each run folder it reads every summary_*.csv and bz_draws_*.csv (one per job) and writes, in that folder,
  main_table.csv     one row per model and study year, with dW = welfare - W0 (W0 = BASE, no large load)
  main_table.tex     rows for the report's main table (sums over study years, 2032 MW)
  bz_draws_all.csv   every BZ draw with dW summed over years
  bz_draws.pdf/.png  BZ dW over the draws against OPT (needs matplotlib)
With more than one folder it also writes results/sensitivity.csv and .tex, one row per folder.

BZ_min and BZ_max are the draws with the lowest and highest welfare summed over years, across all BZ jobs.
OPT (iii) is also compared with BASE_iii (no large load, upgrades allowed), when that run exists:
dW_iii_vs_base3 removes the part of the upgrade gain that comes from cheaper dispatch of background demand.
Needs pandas (on ORCD: module load miniforge).
"""
import glob, os, sys
import pandas as pd

ORDER = ["BASE", "BASE_iii", "BZ_min", "BZ_max", "OPT_i", "OPT_ii", "OPT_iii"]
LABEL = {"BZ_min": "BZ, lowest draw", "BZ_max": "BZ, highest draw", "OPT_i": "OPT (i)", "OPT_ii": "OPT (ii)",
         "OPT_iii": "OPT (iii)"}


def read_run(d):
    files = sorted(glob.glob(os.path.join(d, "summary_*.csv")))
    if not files:
        sys.exit(f"no summary_*.csv in {d}")
    parts = []
    for f in files:
        x = pd.read_csv(f)
        x["src"] = os.path.basename(f)
        parts.append(x)
    s = pd.concat(parts, ignore_index=True)
    # BZ_min / BZ_max: one pair per BZ job; keep the global lowest and highest by welfare summed over years
    bz = s[s.model.isin(["BZ_min", "BZ_max"])]
    bad = bz.groupby(["src", "model"]).welfare_M.apply(lambda w: w.isna().any())
    bz = bz[~bz.set_index(["src", "model"]).index.isin(bad[bad].index)]   # a draw whose evaluation failed has NaN welfare
    keep = s[~s.model.isin(["BZ_min", "BZ_max"])]
    if len(bz):
        tot = bz.groupby(["src", "model"]).welfare_M.sum().reset_index()
        lo = tot.loc[tot.welfare_M.idxmin()]; hi = tot.loc[tot.welfare_M.idxmax()]
        pick_lo = bz[(bz.src == lo.src) & (bz.model == lo.model)].assign(model="BZ_min")
        pick_hi = bz[(bz.src == hi.src) & (bz.model == hi.model)].assign(model="BZ_max")
        keep = pd.concat([keep, pick_lo, pick_hi], ignore_index=True)
    # a model run twice (e.g. a rerun) keeps its last file
    keep = keep.drop_duplicates(["model", "year"], keep="last")
    return keep


def add_dw(s):
    s = s.copy()
    w0 = s[s.model == "BASE"].set_index("year").welfare_M
    s["dW_M"] = s.apply(lambda r: r.welfare_M - w0[r.year] if r.year in w0.index else float("nan"), axis=1)
    w3 = s[s.model == "BASE_iii"].set_index("year").welfare_M
    s["dW_iii_vs_base3_M"] = s.apply(lambda r: r.welfare_M - w3[r.year]
                                     if (r.model == "OPT_iii" and r.year in w3.index) else float("nan"), axis=1)
    s["order"] = s.model.map({m: i for i, m in enumerate(ORDER)})
    return s.sort_values(["order", "year"]).drop(columns="order")


def bz_draws(d, w0):
    files = sorted(glob.glob(os.path.join(d, "bz_draws_*.csv")))
    if not files:
        return None
    b = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    b = b[b.welfare_M.notna()].drop_duplicates(["draw", "year"], keep="last")   # failed evaluations (NaN) are dropped
    b["dW_M"] = b.apply(lambda r: r.welfare_M - w0.get(r.year, float("nan")), axis=1)
    full = b.groupby("draw").year.nunique()
    b = b[b.draw.isin(full[full == b.year.nunique()].index)]   # only draws with every year evaluated
    g = b.groupby("draw").agg(welfare_M=("welfare_M", "sum"), dW_M=("dW_M", "sum"),
                              firm_GW_2032=("firm_GW", "last"), n_zeroed_2032=("n_zeroed_by_threshold", "last"),
                              removed_GW_2032=("removed_by_threshold_GW", "last")).reset_index()
    return g


def fmt(x, nd=1):
    return "--" if pd.isna(x) else f"{x:,.{nd}f}"


def main_tex(s):
    yl = s.year.max()
    lines = []
    for m in ["BZ_min", "BZ_max", "OPT_i", "OPT_ii", "OPT_iii"]:
        x = s[s.model == m]
        if not len(x):
            continue
        last = x[x.year == yl].iloc[0]
        lines.append(" & ".join([LABEL[m], fmt(last.firm_GW, 2), fmt(last.MW_equiv_GW, 2), str(int(last.n_admitted)),
                                 str(int(last.n_zeroed_by_threshold)) if m.startswith("BZ") else "--",
                                 fmt(last.upg_GW, 2), fmt(x.upg_cost_M.sum()), fmt(x.dW_M.sum())]) + r" \\")
    head = (f"% Model & firm GW {yl} & MW-equiv GW {yl} & admitted {yl} & zeroed by threshold {yl} & "
            f"upgrades GW {yl} & upgrade cost $M (sum of years) & dW $M (sum of years)")
    return head + "\n" + "\n".join(lines) + "\n"


def summarize(d, base_from=None):
    s = read_run(d)
    base = s[s.model == "BASE"]
    if base_from and (base.empty or base.welfare_M.isna().any()):
        b2 = read_run(base_from)
        b2 = b2[b2.model == "BASE"]
        if len(b2) and b2.welfare_M.notna().all():
            s = pd.concat([s[s.model != "BASE"], b2], ignore_index=True)
            print(f"[{d}] BASE (W0) taken from {base_from}")
    s = add_dw(s)
    s.to_csv(os.path.join(d, "main_table.csv"), index=False)
    open(os.path.join(d, "main_table.tex"), "w").write(main_tex(s))
    w0 = s[s.model == "BASE"].set_index("year").welfare_M.to_dict()
    if not w0:
        print(f"[{d}] WARNING: no BASE run, dW is NaN (run MODELS=base for this folder)")
    g = bz_draws(d, w0)
    if g is not None:
        g.to_csv(os.path.join(d, "bz_draws_all.csv"), index=False)
        plot_draws(d, g, s)
    tot = s.groupby("model").agg(dW_M=("dW_M", "sum"), welfare_M=("welfare_M", "sum")).reindex(
        [m for m in ORDER if m in set(s.model)])
    print(f"\n== {d}")
    print(tot.round(1).to_string())
    if g is not None:
        print(f"BZ over {len(g)} draws: dW min {g.dW_M.min():.1f}, median {g.dW_M.median():.1f}, max {g.dW_M.max():.1f} $M")
    return s, g


def plot_draws(d, g, s):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.ticker
    except ImportError:
        print("matplotlib not found, skipping bz_draws.pdf")
        return
    y = "dW_M" if g.dW_M.notna().all() else "welfare_M"
    gs = g.sort_values(y).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    ax.plot(range(1, len(gs) + 1), gs[y] / 1e3, "o", color="#4d4d4d", ms=4, label="BZ, one tie-breaking draw")
    styles = {"OPT_i": ("#2a78d6", ":"), "OPT_ii": ("#2a78d6", "-"), "OPT_iii": ("#e07b39", "--")}
    for m, (c, ls) in styles.items():
        x = s[s.model == m]
        if len(x) and x[y].notna().all():
            ax.axhline(x[y].sum() / 1e3, color=c, ls=ls, lw=1.2, label=LABEL[m])
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_xlabel("BZ draws, sorted by welfare")
    ax.set_ylabel(("$\\Delta W$" if y == "dW_M" else "welfare") + ", sum of study years [\\$B]")
    ax.legend(fontsize=7, frameon=False, loc="best")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(d, f"bz_draws.{ext}"), dpi=200)
    plt.close(fig)


def main():
    args = sys.argv[1:]
    base_from = None
    if "--base-from" in args:
        i = args.index("--base-from"); base_from = args[i + 1]; del args[i:i + 2]
    dirs = args or ["results/full_s2"]
    rows = []
    for d in dirs:
        s, g = summarize(d, base_from)
        tot = s.groupby("model").dW_M.sum()
        yl = s.year.max()
        f = lambda m, c: s[(s.model == m) & (s.year == yl)][c].iloc[0] if ((s.model == m) & (s.year == yl)).any() else float("nan")
        rows.append(dict(run=os.path.basename(os.path.normpath(d)),
                         BZ_min_dW_M=g.dW_M.min() if g is not None else float("nan"),
                         BZ_median_dW_M=g.dW_M.median() if g is not None else float("nan"),
                         BZ_max_dW_M=g.dW_M.max() if g is not None else float("nan"),
                         OPT_i_dW_M=tot.get("OPT_i", float("nan")), OPT_ii_dW_M=tot.get("OPT_ii", float("nan")),
                         OPT_iii_dW_M=tot.get("OPT_iii", float("nan")),
                         BZ_max_firm_GW=f("BZ_max", "firm_GW"), OPT_ii_firm_GW=f("OPT_ii", "firm_GW")))
    if len(dirs) > 1:
        t = pd.DataFrame(rows)
        out = os.path.join(os.path.dirname(os.path.normpath(dirs[0])), "sensitivity")
        t.to_csv(out + ".csv", index=False)
        with open(out + ".tex", "w") as fh:
            fh.write("% run & BZ dW min / median / max & OPT (ii) dW & OPT (ii) - BZ median & OPT (iii) dW ($M, sum of years)\n")
            for r in rows:
                fh.write(" & ".join([r["run"].replace("_", r"\_"),
                                     f'{fmt(r["BZ_min_dW_M"],0)} / {fmt(r["BZ_median_dW_M"],0)} / {fmt(r["BZ_max_dW_M"],0)}',
                                     fmt(r["OPT_ii_dW_M"], 0), fmt(r["OPT_ii_dW_M"] - r["BZ_median_dW_M"], 0),
                                     fmt(r["OPT_iii_dW_M"], 0)]) + r" \\" + "\n")
        print(f"\nsensitivity table: {out}.csv, {out}.tex")


if __name__ == "__main__":
    main()
