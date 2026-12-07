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
When a draw appears in more than one bz_draws file (re-scored with bzeval, or rerun), the newest file wins.
MW_equiv for BZ uses beta from a folder name containing beta<value>, else 0.7.
OPT (iii) is also compared with BASE_iii (no large load, upgrades allowed), when that run exists:
dW_iii_vs_base3 removes the part of the upgrade gain that comes from cheaper dispatch of background demand.
Needs pandas (on ORCD: module load miniforge).
"""
import glob, math, os, re, sys
import pandas as pd

ORDER = ["BASE", "BASE_iii", "BZ_min", "BZ_max", "OPT_i", "OPT_ii", "OPT_iii"]
LABEL = {"BZ_min": "BZ, lowest draw", "BZ_max": "BZ, highest draw", "OPT_i": "OPT (i)", "OPT_ii": "OPT (ii)",
         "OPT_iii": "OPT (iii)"}


def read_csvs(files):
    """Read each file with its name in src; an empty file (a job that has not written yet) is skipped."""
    out = []
    for f in files:
        try:
            out.append(pd.read_csv(f).assign(src=os.path.basename(f)))
        except pd.errors.EmptyDataError:
            pass                                   # BZ jobs with BZ_EVAL=false write an empty summary
    return pd.concat(out, ignore_index=True) if out else None


def by_mtime(files):
    """Oldest first, so drop_duplicates(keep="last") keeps the newest result (a re-scored draw or a rerun)."""
    return sorted(files, key=os.path.getmtime)


def run_beta(d):
    m = re.search(r"beta([0-9.]+)", os.path.basename(os.path.normpath(d)))
    return float(m.group(1).rstrip(".")) if m else 0.7


def draws_per_year(d, warn=False):
    """Every BZ draw and year, newest file winning; failed evaluations (NaN welfare) dropped."""
    files = by_mtime(glob.glob(os.path.join(d, "bz_draws_d*.csv")))
    if not files:
        return None
    b = read_csvs(files)
    if b is None:
        return None
    b = b.drop_duplicates(["draw", "year"], keep="last")
    b = b[b.welfare_M.notna()]
    full = b.groupby("draw").year.nunique()
    b = b[b.draw.isin(full[full == b.year.nunique()].index)]      # only draws with every year evaluated
    hi = b[b.shed_MWh > 1.0] if warn else b.iloc[0:0]
    for (dr, src), x in hi.groupby(["draw", "src"]):
        print(f"[{d}] draw {dr} ({src}): background shed {x.shed_MWh.max():.1f} MWh/yr")
    return b


def read_run(d):
    files = by_mtime(glob.glob(os.path.join(d, "summary_*.csv")))
    if not files:
        return None
    s = read_csvs(files)
    if s is None:
        return None
    keep = s[~s.model.isin(["BZ_min", "BZ_max"])]
    keep = keep.drop_duplicates(["model", "year"], keep="last")     # a model run twice keeps its newest file
    # BZ_min / BZ_max come from the deduplicated per-draw results, so a re-scored draw replaces its old value
    b = draws_per_year(d)
    if b is not None and len(b):
        beta = run_beta(d)
        tot = b.groupby("draw").welfare_M.sum()
        picks = []
        for lab, dr in (("BZ_min", tot.idxmin()), ("BZ_max", tot.idxmax())):
            x = b[b.draw == dr].copy()
            x["model"] = lab
            x["MW_equiv_GW"] = x.firm_GW + beta * x.curt_served_avg_GW
            x["upg_GW"] = 0.0; x["upg_cost_M"] = 0.0                  # BZ builds no upgrades
            x["bz_draw"] = dr
            picks.append(x.drop(columns=["draw"]))
        keep = pd.concat([keep] + picks, ignore_index=True)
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
    b = draws_per_year(d, warn=True)
    if b is None or not len(b):
        return None
    b = b.copy()
    b["dW_M"] = b.apply(lambda r: r.welfare_M - w0.get(r.year, float("nan")), axis=1)
    b = b.sort_values(["draw", "year"])
    g = b.groupby("draw").agg(welfare_M=("welfare_M", "sum"), dW_M=("dW_M", lambda x: x.sum(min_count=len(x))),
                              firm_GW_2032=("firm_GW", "last"), n_zeroed_2032=("n_zeroed_by_threshold", "last"),
                              removed_GW_2032=("removed_by_threshold_GW", "last"),
                              max_shed_MWh=("shed_MWh", "max"), src=("src", "last")).reset_index()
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
                                 fmt(last.upg_GW, 2), fmt(x.upg_cost_M.sum()), fmt(x.dW_M.sum(min_count=len(x)))]) + r" \\")
    head = (f"% Model & firm GW {yl} & MW-equiv GW {yl} & admitted {yl} & zeroed by threshold {yl} & "
            f"upgrades GW {yl} & upgrade cost $M (sum of years) & dW $M (sum of years)")
    return head + "\n" + "\n".join(lines) + "\n"


def summarize(d, base_from=None):
    s = read_run(d)
    if s is None:
        print(f"\n== {d}: no results yet, skipped")
        return None, None
    base = s[s.model == "BASE"]
    if base_from is None and "beta" in os.path.basename(os.path.normpath(d)):
        base_from = os.path.join(os.path.dirname(os.path.normpath(d)), "full_s2")   # W0 does not depend on beta
    if base_from and (base.empty or base.welfare_M.isna().any()):
        b2 = read_run(base_from)
        b2 = b2[b2.model == "BASE"] if b2 is not None else pd.DataFrame()
        if len(b2) and b2.welfare_M.notna().all():
            s = pd.concat([s[s.model != "BASE"], b2], ignore_index=True)
            print(f"[{d}] BASE (W0) taken from {base_from}")
    s = add_dw(s)
    s.to_csv(os.path.join(d, "main_table.csv"), index=False)
    open(os.path.join(d, "main_table.tex"), "w").write(main_tex(s))
    w0 = s[s.model == "BASE"].set_index("year").welfare_M.to_dict()
    if not w0 or any(pd.isna(v) for v in w0.values()):
        print(f"[{d}] WARNING: BASE (W0) missing or NaN here, so dW is NaN; rerun MODELS=base or pass --base-from DIR")
    g = bz_draws(d, w0)
    if g is not None:
        g.to_csv(os.path.join(d, "bz_draws_all.csv"), index=False)
        plot_draws(d, g, s)
    nan_sum = lambda x: x.sum(min_count=len(x))      # any NaN year makes the sum NaN instead of 0
    tot = s.groupby("model").agg(dW_M=("dW_M", nan_sum), welfare_M=("welfare_M", nan_sum)).reindex(
        [m for m in ORDER if m in set(s.model)])
    print(f"\n== {d}")
    print(tot.round(1).to_string())
    if g is not None:
        print(f"BZ over {len(g)} draws: dW min {g.dW_M.min():.1f}, median {g.dW_M.median():.1f}, max {g.dW_M.max():.1f} $M")
    return s, g


def plot_draws(d, g, s):
    """Draws in the order they were run. Left, every model on one scale with direct labels.
    Right, the BZ draws alone on a zoomed axis so the spread over tie-breaks is visible."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.ticker as mt
    except ImportError:
        print("matplotlib not found, skipping bz_draws.pdf")
        return
    y = "dW_M" if g.dW_M.notna().all() else "welfare_M"
    gs = g.sort_index()                       # in the order the draws were run, not sorted by welfare
    bz = gs[y].to_numpy() / 1e3
    xs = gs.index.to_numpy()
    n = int(xs.max())
    opt = {}
    for m in ("OPT_i", "OPT_ii", "OPT_iii"):
        x = s[s.model == m]
        if len(x) and x[y].notna().all():
            opt[m] = x[y].sum() / 1e3
    grey, blue, orange = "#4d4d4d", "#2a78d6", "#e07b39"
    styles = {"OPT_i": (blue, ":"), "OPT_ii": (blue, "-"), "OPT_iii": (orange, "--")}
    def main_panel(ax):
        for m, v in opt.items():
            c, ls = styles[m]
            ax.axhline(v, color=c, ls=ls, lw=1.3)
            ax.text(n + 1.0, v, f"{LABEL[m]}  {v:.1f}", color=c, va="center", ha="left", fontsize=8)
        ax.plot(xs, bz, "o", color=grey, ms=3.5)
        ax.text(n + 1.0, bz.mean(), f"BZ draws  {bz.min():.1f}\u2013{bz.max():.1f}", color=grey,
                va="center", ha="left", fontsize=8)
        ax.set_xlim(0.3, n + 0.5)
        ax.yaxis.set_major_locator(mt.MultipleLocator(5))
        ax.yaxis.set_minor_locator(mt.MultipleLocator(1))
        ax.xaxis.set_major_locator(mt.MultipleLocator(5))
        ax.set_xlabel("BZ draw")
        ax.set_ylabel(("$\\Delta W$" if y == "dW_M" else "welfare") + ", sum of study years [\\$B]")
        ax.set_title("All models", fontsize=9, loc="left")
    fig, (ax, az) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"width_ratios": [1.5, 1]})
    main_panel(ax)
    az.plot(xs, bz, "o", color=grey, ms=3.5)
    az.axhline(bz.mean(), color=grey, lw=0.6, ls=(0, (2, 2)))
    az.text(n, bz.mean(), f"mean {bz.mean():.2f}", color=grey, va="bottom", ha="right", fontsize=7)
    az.yaxis.set_major_locator(mt.MultipleLocator(0.2))
    az.yaxis.set_major_formatter(mt.FormatStrFormatter("%.1f"))
    az.xaxis.set_major_locator(mt.MultipleLocator(5))
    az.set_xlim(0.3, n + 0.7)
    az.set_xlabel("BZ draw")
    az.set_title(f"BZ draws only, zoomed (spread {bz.max() - bz.min():.2f})", fontsize=9, loc="left")
    for a in (ax, az):
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
        a.tick_params(labelsize=8)
    fig.tight_layout(w_pad=2.5)
    fig.subplots_adjust(left=0.08)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(d, f"bz_draws.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7.5, 3.0))
    main_panel(ax)
    ax.set_title("", loc="left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(labelsize=8)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(d, f"bz_draws_main.{ext}"), dpi=300, bbox_inches="tight")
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
        if s is None:
            continue
        tot = s.groupby("model").dW_M.agg(lambda x: x.sum(min_count=len(x)))
        yl = s.year.max()
        f = lambda m, c: s[(s.model == m) & (s.year == yl)][c].iloc[0] if ((s.model == m) & (s.year == yl)).any() else float("nan")
        rows.append(dict(run=os.path.basename(os.path.normpath(d)),
                         BZ_min_dW_M=g.dW_M.min() if g is not None else float("nan"),
                         BZ_median_dW_M=g.dW_M.median() if g is not None else float("nan"),
                         BZ_max_dW_M=g.dW_M.max() if g is not None else float("nan"),
                         OPT_i_dW_M=tot.get("OPT_i", float("nan")), OPT_ii_dW_M=tot.get("OPT_ii", float("nan")),
                         OPT_iii_dW_M=tot.get("OPT_iii", float("nan")),
                         BZ_max_firm_GW=f("BZ_max", "firm_GW"), OPT_ii_firm_GW=f("OPT_ii", "firm_GW")))
    if len(rows) > 1:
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
