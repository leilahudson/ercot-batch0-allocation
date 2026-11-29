"""Build the inputs of the Texas study from the TA's Texas2k series25 data.

Reads the course data folder (Texas2k_series25_2025.m, Texas2k_nodal_*_hourly.csv, load_index.csv) and writes,
under --out (default data/texas2k):

  Texas2k_series25_2025.m   copy of the case (CASE_FILE)
  profiles.csv              the 72 representative hours: day, hour, days_weight, lf_<zone>, wind_cf, solar_cf
  gen_avail.csv             hourly availability factor of every generator (rows = profiles.csv rows, columns = mpc.gen rows)
  bus_coords.csv            bus_id, lat, lon from mpc.bus_data (COORD_CSV)
  base_reinforcement.csv    rating added to each branch so background demand is N-1 secure in every study year

Representative days (same rule as the proposal, applied to the TA data):
  summer peak day   highest hourly demand in June-September, stands for 122 days
  winter peak day   highest hourly demand in December-February, 90 days
  spring day        lowest hourly net load (demand - wind - solar) in March-May, 153 days

Demand. The TA's nodal demand is exactly case Pd x one 2025 shape per weather zone, so lf_<zone>(t) is
zone load(t) / zone case Pd. scenario.jl's D = Pd x lf x growth then reproduces the TA's 2025 load at every bus.
lf can exceed 1 (Far West's 2025 peak is 1.35 times its summer-peak snapshot Pd).

Availability. Wind, solar and hydro use the factor of their own bus (hydro capped at 1). Every other unit,
batteries included, gets 1. scenario.jl sets batteries itself (BATTERY_AF, BATTERY_HOURS).

Base reinforcement. The TA's case was built and checked with all lines in service. Under N-1 it cannot
serve its own 2025 load in 48 of the 72 hours. This step finds the least-cost rating increase, at the same
C_l as the model (UPG_COST x reactance / median line reactance, transformers at UPG_COST), with which the
final study year's background demand is N-1 secure in every representative hour, without any large load.
It is solved by constraint generation on the PTDF form with HiGHS. Raised branches get 1 MW of margin.

Usage:  python3 prep/prepare_texas2k.py --src /path/to/ta_data [--out data/texas2k] [--no-reinforce]
Needs numpy, pandas, scipy (HiGHS).
"""
import argparse, os, re, shutil, sys, time
import numpy as np, pandas as pd

CASE = "Texas2k_series25_2025.m"
ZONE = {1: "FWES", 2: "NRTH", 3: "WEST", 4: "SOUT", 5: "NCEN", 6: "SCEN", 7: "COAS", 8: "EAST"}   # scenario.jl AREA_ZONE
DAY_WEIGHT = {"summer": 122, "winter": 90, "spring": 153}


def mp_block(txt, name):
    m = re.search(r"mpc\.%s\s*=\s*\[(.*?)\];" % name, txt, re.S)
    rows = [l.split("%")[0].strip().rstrip(";").split() for l in m.group(1).split("\n")]
    return np.array([[float(v) for v in r] for r in rows if r])


def mp_cells(txt, name):
    m = re.search(r"mpc\.%s\s*=\s*\{(.*?)\};" % name, txt, re.S)
    return [s.strip().strip(";").strip("'") for s in m.group(1).split("\n") if s.strip()]


def shift_factors(nb, fr, to, b, slack):
    """PTDF and LODF as in network.jl"""
    nl = len(fr); A = np.zeros((nl, nb)); A[np.arange(nl), fr] = 1.0; A[np.arange(nl), to] = -1.0
    Bf = b[:, None] * A; Bbus = A.T @ Bf
    ns = [i for i in range(nb) if i != slack]
    PTDF = np.zeros((nl, nb)); PTDF[:, ns] = np.linalg.solve(Bbus[np.ix_(ns, ns)], Bf[:, ns].T).T
    H = PTDF @ A.T; den = 1 - np.diag(H); ok = den > 1e-5
    LODF = H / np.maximum(den, 1e-5)[None, :]; LODF[:, ~ok] = 0.0; np.fill_diagonal(LODF, 0.0)
    return PTDF, LODF, ok


def reinforce(B, G, L, C, typ, D, f, growth, alpha, upg_cost, tol=0.01):
    """least-cost x >= 0 on all branches so every hour's background demand x growth is served N-1 secure"""
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix, vstack
    bid = B[:, 0].astype(int); ix = {b: i for i, b in enumerate(bid)}; nb = len(bid)
    fr = np.array([ix[int(v)] for v in L[:, 0]]); to = np.array([ix[int(v)] for v in L[:, 1]])
    tap = np.where(L[:, 8] == 0, 1.0, L[:, 8]); b = 100.0 / (L[:, 3] * tap); rate = L[:, 5]
    slack = int(np.where(B[:, 1] == 3)[0][0])
    PTDF, LODF, ok = shift_factors(nb, fr, to, b, slack)
    expand = L[:, 8] == 0
    Cl = np.where(expand, upg_cost * L[:, 3] / np.median(L[expand, 3]), upg_cost)
    gcol = np.array([ix[int(v)] for v in G[:, 0]]); P = G[:, 8]; cost = C[:, 5]
    lcol = np.where(B[:, 2] > 0)[0]
    Gp, Lp = PTDF[:, gcol], PTDF[:, lcol]
    T, ng, nl = D.shape[0], len(P), len(rate)
    nv = T * ng + nl
    Pb = f * P[None, :]; Pb[:, np.array(typ) == "es"] = 0.0        # batteries off: valid for any BATTERY_AF >= 0
    d = D * growth; F0 = -(Lp @ d.T).T                              # T x nl, flow of the demand alone
    c = np.r_[np.tile(cost * 1e-3, T), Cl]                         # small generation cost picks a sensible dispatch
    bounds = [(0, p) for t in range(T) for p in Pb[t]] + [(0, None)] * nl
    Aeq = np.zeros((T, nv)); beq = d.sum(1)
    for t in range(T): Aeq[t, t * ng:(t + 1) * ng] = 1.0
    rows, rhs = [], []
    for it in range(30):
        r = linprog(c, A_ub=vstack(rows).tocsr() if rows else None, b_ub=np.array(rhs) if rows else None,
                    A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
        if r.status != 0:
            sys.exit("reinforcement LP failed: " + r.message)
        x = r.x[-nl:]; new = 0
        for t in range(T):
            F = Gp @ r.x[t * ng:(t + 1) * ng] + F0[t]
            for l in np.where(np.abs(F) - (rate + x) > tol)[0]:
                s = np.sign(F[l]); row = np.zeros(nv); row[t * ng:(t + 1) * ng] = s * Gp[l]; row[T * ng + l] = -1.0
                rows.append(csr_matrix(row)); rhs.append(rate[l] - s * F0[t, l]); new += 1
            post = F[:, None] + LODF * (F * ok)[None, :]
            viol = np.abs(post) - alpha * (rate + x)[:, None]; w = viol.argmax(1)
            for l in np.where(viol[np.arange(nl), w] > tol)[0]:
                cc = w[l]; s = np.sign(post[l, cc]); row = np.zeros(nv)
                row[t * ng:(t + 1) * ng] = s * (Gp[l] + LODF[l, cc] * Gp[cc]); row[T * ng + l] = -alpha
                rows.append(csr_matrix(row)); rhs.append(alpha * rate[l] - s * (F0[t, l] + LODF[l, cc] * F0[t, cc])); new += 1
        print("  round %d: %d cuts (+%d), %d branches raised, %.0f MW, $%.2fM/yr" %
              (it + 1, len(rows), new, (x > 0.5).sum(), x[x > 0.5].sum(), (Cl * x).sum() / 1e6), flush=True)
        if new == 0:
            break
    x = np.where(x > 0.5, np.ceil(x) + 1.0, 0.0)
    return x, Cl, expand, bid[fr], bid[to]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True, help="folder with the TA's Texas2k series25 files")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "data", "texas2k"))
    ap.add_argument("--growth", type=float, default=0.01, help="GROWTH in config.jl")
    ap.add_argument("--base-year", type=int, default=2025)
    ap.add_argument("--final-year", type=int, default=2032, help="last study year, the reinforcement covers it")
    ap.add_argument("--alpha", type=float, default=1.15, help="ALPHA in config.jl")
    ap.add_argument("--upg-cost", type=float, default=20000.0, help="UPG_COST in config.jl")
    ap.add_argument("--no-reinforce", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    src = lambda n: os.path.join(a.src, n)

    txt = open(src(CASE)).read()
    B, G, L, C = (mp_block(txt, n) for n in ("bus", "gen", "branch", "gencost"))
    typ = mp_cells(txt, "gen_data"); latlon = np.array([[float(v) for v in s.split()] for s in mp_cells(txt, "bus_data")])
    assert len(typ) == len(G) and len(latlon) == len(B) and (L[:, 10] > 0).all()
    bid = B[:, 0].astype(int); ix = {b: i for i, b in enumerate(bid)}; area = B[:, 6].astype(int)
    print("case: %d buses, %d branches, %d generators, %.1f GW Pd" % (len(B), len(L), len(G), B[:, 2].sum() / 1e3))

    li = pd.read_csv(src("load_index.csv"))
    assert (li.bus_id.values == bid[B[:, 2] > 0]).all(), "demand columns are not the Pd > 0 buses in mpc.bus order"
    print("reading hourly files ...", flush=True)
    D8760 = pd.read_csv(src("Texas2k_nodal_demand_hourly.csv")).to_numpy() * 1000.0      # GW -> MW, one column per load
    cf = {t: pd.read_csv(src("Texas2k_nodal_%s_cap_hourly.csv" % t)).to_numpy() for t in ("pv", "wd", "hy")}
    assert D8760.shape == (8760, len(li)) and all(v.shape == (8760, len(B)) for v in cf.values())

    # availability factor of every generator in every hour
    gcol = np.array([ix[int(v)] for v in G[:, 0]]); typ_a = np.array(typ); P = G[:, 8]
    f = np.ones((8760, len(G)))
    for t in ("pv", "wd", "hy"):
        s = typ_a == t; f[:, s] = np.minimum(cf[t][:, gcol[s]], 1.0)
    ws = (f[:, np.isin(typ_a, ["pv", "wd"])] * P[np.isin(typ_a, ["pv", "wd"])]).sum(1)
    dem = D8760.sum(1); net = dem - ws
    stamp = pd.date_range("%d-01-01" % a.base_year, periods=8760, freq="h")     # CST, hour beginning
    mo = stamp.month.values
    pick = {"summer": stamp[np.where(np.isin(mo, [6, 7, 8, 9]), dem, -np.inf).argmax()].date(),
            "winter": stamp[np.where(np.isin(mo, [12, 1, 2]), dem, -np.inf).argmax()].date(),
            "spring": stamp[np.where(np.isin(mo, [3, 4, 5]), net, np.inf).argmin()].date()}
    rows = [h for k in ("summer", "winter", "spring") for h in np.where(stamp.date == pick[k])[0]]
    wts = [DAY_WEIGHT[k] for k in ("summer", "winter", "spring") for _ in range(24)]
    for k in pick:
        print("  %s day %s (%d days)" % (k, pick[k], DAY_WEIGHT[k]))

    # profiles.csv
    zpd = {z: B[area == z, 2].sum() for z in ZONE}
    la = area[[ix[b] for b in li.bus_id]]
    pr = pd.DataFrame({"day": [str(stamp[h].date()) for h in rows], "hour": [stamp[h].hour + 1 for h in rows],
                       "days_weight": np.array(wts, float)})
    for z, name in ZONE.items():
        pr["lf_" + name] = D8760[rows][:, la == z].sum(1) / zpd[z]
    Pw, Ps = P[typ_a == "wd"], P[typ_a == "pv"]
    pr["wind_cf"] = (f[rows][:, typ_a == "wd"] * Pw).sum(1) / Pw.sum()     # system-wide, for reference only
    pr["solar_cf"] = (f[rows][:, typ_a == "pv"] * Ps).sum(1) / Ps.sum()
    assert abs(pr.days_weight.sum() - 8760) < 1e-9
    pr.to_csv(os.path.join(a.out, "profiles.csv"), index=False, float_format="%.6f")
    # check: scenario.jl's D = Pd x lf reproduces the TA's nodal demand
    Drec = np.column_stack([B[ix[b], 2] * pr["lf_" + ZONE[za]].values for b, za in zip(li.bus_id, la)])
    print("profiles.csv: 72 hours, max |Pd x lf - TA demand| = %.3f MW" % np.abs(Drec - D8760[rows]).max())

    pd.DataFrame(f[rows], columns=["g%d" % (g + 1) for g in range(len(G))]).to_csv(
        os.path.join(a.out, "gen_avail.csv"), index=False, float_format="%.5f")
    pd.DataFrame({"bus_id": bid, "lat": latlon[:, 0], "lon": latlon[:, 1]}).to_csv(os.path.join(a.out, "bus_coords.csv"), index=False)
    shutil.copy(src(CASE), os.path.join(a.out, CASE))
    print("gen_avail.csv, bus_coords.csv, %s written" % CASE)

    if not a.no_reinforce:
        g = (1 + a.growth) ** (a.final_year - a.base_year)
        print("base reinforcement for %d background demand (x %.4f), alpha %.2f ..." % (a.final_year, g, a.alpha), flush=True)
        Dbus = np.zeros((len(rows), len(B))); Dbus[:, B[:, 2] > 0] = D8760[rows]
        t0 = time.time()
        x, Cl, expand, fb, tb = reinforce(B, G, L, C, typ, Dbus[:, B[:, 2] > 0], f[rows], g, a.alpha, a.upg_cost)
        up = np.where(x > 0)[0]
        pd.DataFrame({"branch_row": up + 1, "fbus": fb[up], "tbus": tb[up], "transformer": (~expand[up]).astype(int),
                      "rateA_MW": L[up, 5], "add_MW": x[up], "cost_per_yr": Cl[up] * x[up]}).to_csv(
            os.path.join(a.out, "base_reinforcement.csv"), index=False)
        print("base_reinforcement.csv: %d branches (%d transformers), %.0f MW, $%.2fM/yr (%.0f s)" %
              (len(up), (~expand[up]).sum(), x.sum(), (Cl * x).sum() / 1e6, time.time() - t0))


if __name__ == "__main__":
    main()
