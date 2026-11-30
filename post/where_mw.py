"""Where the MW go: compares the allocations of BZ and OPT load by load, for Section 5 of the report.

    python3 post/where_mw.py [results/full_s2]

Reads alloc_OPT_i.csv, alloc_OPT_ii.csv, alloc_OPT_iii.csv (if present) and alloc_BZ_draw<d>.csv for every
BZ draw that has an evaluation in bz_draws_d*.csv. Writes, in the folder,
  where_by_zone.csv    2032 requested MW, firm MW and average curtailable MW served by weather zone and model
  where_bz_zeroed.csv  every load BZ's threshold sets to zero in some draw and year, with what OPT gives it
  where_pclr.csv       each PCLR's curtailable allocation and the share of it served, by model, 2032
and prints the numbers the report quotes. BZ figures are averaged over draws unless stated.
"""
import glob, os, sys
import pandas as pd

ZONE = {1: "Far West", 2: "North", 3: "West", 4: "South", 5: "North Central", 6: "South Central",
        7: "Coast", 8: "East"}
EPS = 1e-3


def load(f, label):
    a = pd.read_csv(f)
    a["model"] = label
    a["zone"] = a.area.map(ZONE)
    return a


def bz_draws(d):
    """Draws with an evaluation (newest bz_draws file wins), so their alloc file holds served curtailable MW."""
    files = sorted(glob.glob(os.path.join(d, "bz_draws_d*.csv")), key=os.path.getmtime)
    parts = []
    for f in files:
        try:
            parts.append(pd.read_csv(f))
        except pd.errors.EmptyDataError:
            pass
    if not parts:
        return []
    b = pd.concat(parts).drop_duplicates(["draw", "year"], keep="last")
    b = b[b.welfare_M.notna()]
    return sorted(b.draw.unique())


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "results/full_s2"
    opt = {m: os.path.join(d, f"alloc_OPT_{m}.csv") for m in ("i", "ii", "iii")}
    opt = {m: load(f, f"OPT_{m}") for m, f in opt.items() if os.path.exists(f)}
    draws = [k for k in bz_draws(d) if os.path.exists(os.path.join(d, f"alloc_BZ_draw{k}.csv"))]
    bz = pd.concat([load(os.path.join(d, f"alloc_BZ_draw{k}.csv"), "BZ").assign(draw=k) for k in draws]) \
        if draws else None
    yl = max(a.year.max() for a in opt.values()) if opt else bz.year.max()
    print(f"{d}: OPT variants {sorted(opt)}, {len(draws)} evaluated BZ draws, last year {yl}")

    # ---- by zone, last study year
    rows = []
    req = next(iter(opt.values())) if opt else bz[bz.draw == draws[0]]
    req = req[req.year == yl].groupby("zone").agg(requested_GW=("L", "sum"), n_loads=("k", "count"),
                                                   n_pclr=("pclr", "sum"))
    req["requested_GW"] /= 1e3
    for m, a in opt.items():
        g = a[a.year == yl].groupby("zone").agg(firm=("a", "sum"), curt=("q_avg", "sum"))
        adm = a[(a.year == yl) & (a.a + a.f > EPS)].groupby("zone").k.count()
        rows.append(pd.DataFrame({"model": f"OPT_{m}", "firm_GW": g.firm / 1e3, "curt_served_GW": g.curt / 1e3,
                                  "admitted": adm}).fillna(0))
    if bz is not None:
        b = bz[bz.year == yl]
        g = b.groupby(["draw", "zone"]).agg(firm=("a", "sum"), curt=("q_avg", "sum")).groupby("zone").mean()
        adm = b[b.a + b.f > EPS].groupby(["draw", "zone"]).k.count().groupby("zone").mean()
        rows.append(pd.DataFrame({"model": "BZ_mean", "firm_GW": g.firm / 1e3, "curt_served_GW": g.curt / 1e3,
                                  "admitted": adm}).fillna(0))
    z = pd.concat(rows).reset_index().rename(columns={"index": "zone"}).merge(req.reset_index(), on="zone")
    z.to_csv(os.path.join(d, "where_by_zone.csv"), index=False)
    piv = z.pivot_table(index="zone", columns="model", values="firm_GW").round(2)
    piv.insert(0, "requested_GW", req.requested_GW.round(1))
    print(f"\nFirm GW by zone in {yl} (BZ averaged over draws):")
    print(piv.to_string())

    # ---- loads BZ's threshold sets to zero
    if bz is not None:
        zr = bz[(~bz.pclr) & (bz.amax > EPS) & (bz.amax < bz.theta)]
        per = zr.groupby(["draw", "year"]).agg(n=("k", "count"), MW=("amax", "sum")).groupby("year").agg(
            n_mean=("n", "mean"), n_min=("n", "min"), n_max=("n", "max"), MW_mean=("MW", "mean"))
        print(f"\nLoads BZ's threshold sets to zero (over {len(draws)} draws):")
        print(per.round(1).to_string())
        ks = zr.groupby("k").agg(draws=("draw", "nunique"), years=("year", lambda y: ",".join(map(str, sorted(set(y))))),
                                 zone=("zone", "first"), L_max_MW=("L", "max"), amax_mean_MW=("amax", "mean")).reset_index()
        for m, a in opt.items():
            got = a[a.year == yl].set_index("k")
            ks[f"OPT_{m}_firm_MW_{yl}"] = ks.k.map(got.a).round(1)
        ks.to_csv(os.path.join(d, "where_bz_zeroed.csv"), index=False)
        always = (ks.draws == len(draws)).sum()
        print(f"{len(ks)} loads are zeroed in at least one draw, {always} in every draw.")
        for m in opt:
            c = f"OPT_{m}_firm_MW_{yl}"
            print(f"  of these, OPT ({m}) admits {(ks[c] > EPS).sum()} in {yl}, with {ks[c].sum() / 1e3:.2f} GW firm")

    # ---- PCLRs: how much of the curtailable allocation the network serves
    prow = []
    for m, a in list(opt.items()) + ([("BZ", bz)] if bz is not None else []):
        p = a[(a.year == yl) & a.pclr]
        if m == "BZ":
            p = p.groupby("k").agg(f=("f", "mean"), q_avg=("q_avg", "mean"), a=("a", "mean"),
                                   zone=("zone", "first")).reset_index()
        p = p.assign(model=m if m == "BZ" else f"OPT_{m}", share_served=lambda x: x.q_avg / x.f.where(x.f > EPS))
        prow.append(p[["model", "k", "zone", "a", "f", "q_avg", "share_served"]])
        has_f = p[p.f > EPS]
        idle = has_f[has_f.share_served < 0.01]
        print(f"\n{p.model.iloc[0] if len(p) else m} {yl}: {len(has_f)} PCLRs hold curtailable MW "
              f"({has_f.f.sum() / 1e3:.1f} GW), served on average {has_f.q_avg.sum() / 1e3:.1f} GW "
              f"({100 * has_f.q_avg.sum() / max(has_f.f.sum(), EPS):.0f}%); "
              f"{len(idle)} PCLRs holding {idle.f.sum() / 1e3:.1f} GW receive under 1% of their curtailable MW on average")
    if prow:
        pd.concat(prow).to_csv(os.path.join(d, "where_pclr.csv"), index=False)
    if bz is not None and (bz.q_avg.abs().sum() == 0):
        print("\nNOTE: BZ allocation files have no served curtailable MW; their evaluations may not have run yet.")


if __name__ == "__main__":
    main()
