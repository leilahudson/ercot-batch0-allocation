"""How much does setting the threshold from each load's largest request, instead of year by year, change BZ?

PGRR145 Section 9.3.2(7) applies the minimum allocation in each year: 90% of that year's requested peak
Demand if it is 100 MW or less, otherwise 100 MW. The model uses theta_k = 100 MW, or 0.9 L_k when the
largest request L_k is 100 MW or less, which is stricter in any year whose request is 100 MW or less.

For every evaluated BZ draw this script recomputes BZ's firm allocation from the saved SCOPF allocation
amax with the year-by-year threshold, in ERCOT's order of steps, and sums the MW it adds. Each MW is worth
v = $1M per MW-yr and serving it costs generation, so the sum bounds from above how much BZ's welfare
could rise. OPT's
feasible set only grows under the year-by-year rule, so its welfare cannot fall, and the gap between
OPT (ii) and BZ can shrink by at most that bound (ignoring changes in background shed).

    python3 post/theta_bound.py [results/full_s2]
"""
import glob, os, sys
import pandas as pd

V_M_PER_MW = 1.0      # v_k = $1M per MW-yr, the same for every load
EPS = 1e-3


def evaluated_draws(d):
    files = sorted(glob.glob(os.path.join(d, "bz_draws_d*.csv")), key=os.path.getmtime)
    parts = []
    for f in files:
        try:
            parts.append(pd.read_csv(f))
        except pd.errors.EmptyDataError:
            pass
    b = pd.concat(parts).drop_duplicates(["draw", "year"], keep="last")
    return sorted(b[b.welfare_M.notna()].draw.unique())


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "results/full_s2"
    rows, check = [], []
    for k in evaluated_draws(d):
        f = os.path.join(d, f"alloc_BZ_draw{k}.csv")
        if not os.path.exists(f):
            continue
        a = pd.read_csv(f)
        a = a[~a.pclr.astype(bool)].copy()
        a["theta_year"] = (0.9 * a.L).where(a.L <= 100, 100.0)
        # BZ's firm allocation under ERCOT's order of steps (PGRR145 9.3.2(6)-(7)): lower each year to the
        # smallest SCOPF allocation in any later year, set a year to zero if that is below the year's
        # threshold, and set every earlier year to zero as well
        a = a.sort_values(["k", "year"])
        a["low"] = a.groupby("k").amax.transform(lambda x: x[::-1].cummin()[::-1])
        a["fail"] = (a.low < a.theta_year - EPS) & (a.low > EPS) | (a.low <= EPS)
        a["fail_later"] = a.groupby("k").fail.transform(lambda x: x[::-1].cummax()[::-1].astype(bool))
        a["a_new"] = a.low.where(~a.fail_later, 0.0)
        # check: with the model's threshold the same steps must reproduce the saved allocation
        f2 = (a.low < a.theta - EPS) | (a.low <= EPS)
        f2l = f2.groupby(a.k).transform(lambda x: x[::-1].cummax()[::-1].astype(bool))
        check.append((a.low.where(~f2l, 0.0) - a.a).abs().max())
        a["gain"] = (a.a_new - a.a).clip(lower=0)
        zeroed = (a.a < EPS) & (a.amax > EPS)
        small_req = zeroed & (a.L < a.theta - EPS)               # year's request below the model's threshold
        kept = zeroed & (a.a_new > EPS)                          # kept under the year-by-year threshold
        for y, g in a.groupby("year"):
            rows.append(dict(draw=k, year=y,
                             zeroed=int(zeroed[g.index].sum()),
                             zeroed_req_below_theta=int(small_req[g.index].sum()),
                             could_keep=int(kept[g.index].sum()),
                             could_keep_MW=g.gain.sum()))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(d, "theta_bound.csv"), index=False)
    per_year = t.groupby("year").agg(zeroed=("zeroed", "mean"), req_below_theta=("zeroed_req_below_theta", "mean"),
                                     could_keep=("could_keep", "mean"), could_keep_MW=("could_keep_MW", "mean"),
                                     could_keep_MW_max=("could_keep_MW", "max"))
    print(f"{d}: {t.draw.nunique()} draws, averages over draws "
          f"(check: model's rule reproduces the saved allocation to within {max(check):.3g} MW)")
    print(per_year.round(1).to_string())
    bound = t.groupby("draw").could_keep_MW.sum() * V_M_PER_MW
    print(f"\nUpper bound on BZ's welfare gain under the year-by-year threshold, summed over study years: "
          f"mean ${bound.mean():.0f}M, max ${bound.max():.0f}M over draws")


if __name__ == "__main__":
    main()
