# test_texas.jl — staged checks of the Texas2k setup, run before the full study
#
#   STAGE=1  data only, no solver (a minute or two): network, base reinforcement, hours, availability, sites
#   STAGE=2  + background demand alone, N-1 secure LP per year: must need no shed
#   STAGE=3  + BZ on a small instance (N_LOADS loads, one tie-breaking draw)
#   STAGE=4  + OPT (i), (ii), (iii) on the same small instance; checks OPT (ii) >= BZ and (i) <= (ii) <= (iii)
#
# Stages 1-2 use the full 72 hours. For stages 3-4 use a small instance, e.g.
#   STAGE=4 N_LOADS=10 HOUR_STRIDE=12 SOLVER=gurobi julia --project=. test_texas.jl
# Each stage runs the ones before it. Every check prints PASS or FAIL; the script stops at the first FAIL.

include("batch0.jl")
const STAGE = _env("STAGE", 1)

nfail = 0
function check(ok::Bool, what::String)
    @printf("  %s  %s\n", ok ? "PASS" : "FAIL", what); flush(stdout)
    ok || (global nfail += 1; error("check failed: $what"))
end
approx(a, b, tol) = abs(a - b) <= tol

println("== stage 1: data (CASE_NAME=$CASE_NAME, BATTERY_AF=$BATTERY_AF, BATTERY_HOURS=$BATTERY_HOURS, HOUR_STRIDE=$HOUR_STRIDE)")
@assert CASE_NAME == "texas2k" "this script checks the Texas2k setup"
t0 = time()
net = load_network()
@printf("  network built in %.0f s\n", time() - t0)
check((net.nb, net.nl, net.ng) == (2751, 5344, 1099), "2,751 buses, 5,344 branches, 1,099 generators")
check(sum(.!net.cont_ok) == 835, "835 radial outages skipped, 4,509 outages in N-1")
check(sum(net.expand) == 3993, "3,993 expandable lines (transformers excluded)")
nbat = count(==("battery"), net.fuel)
check(nbat == 121 && approx(sum(net.Pmax[net.fuel .== "battery"]), 14_280.0, 5.0), "121 batteries, 14.3 GW, read as batteries (not free thermal)")
check(count(==("wind"), net.fuel) == 222 && count(==("solar"), net.fuel) == 178 && count(==("hydro"), net.fuel) == 22,
      "222 wind, 178 solar, 22 hydro units")
check(maximum(net.gamma) < 190 && minimum(net.gamma) >= 0, "linear EIA costs read (0 to 186 \$/MWh)")
ru = CSV.read(BASE_UPG_CSV, DataFrame)
L0 = _mp_block(read(CASE_FILE, String), "branch")
check(approx(sum(net.rate) - sum(L0[:, 6]), sum(ru.add_MW), 1e-6), "base reinforcement adds $(round(Int, sum(ru.add_MW))) MW on $(nrow(ru)) branches")

sc = build_scenario(net)
if HOUR_STRIDE == 1
    check(sc.T == 72, "72 representative hours")
    check(findall(sc.stress) == [19, 20, 21, 29, 30, 31, 32], "stress hours are Aug 18 HE19-21 and Feb 20 HE5-8 (CST)")
    check(approx(sum(sc.Nt[sc.stress]), 726.0, 1e-9), "stress hours stand for 726 h/yr")
end
check(approx(sum(sc.Nt), 8760.0, 1e-6), "hour weights sum to 8,760")
for (yi, y, pk) in ((1, 2028, 86.21), (2, 2030, 87.95), (3, 2032, 89.72))
    check(approx(maximum(sum(sc.D[:, yi, :], dims=1)) / 1e3, pk, 0.02), "$y peak background demand $pk GW")
end
bat = net.fuel .== "battery"
batt_t = vec(sum(sc.Pbar[bat, :], dims=1))
if BATTERY_HOURS == "stress"
    check(all(batt_t[.!sc.stress] .== 0.0) && all(approx.(batt_t[sc.stress], BATTERY_AF * 14_280.0, 5.0)),
          "batteries available only in stress hours")
end
if HOUR_STRIDE == 1 && BATTERY_AF == 1.0 && BATTERY_HOURS == "stress"
    for (yi, y, sp) in ((1, 2028, 19.03), (2, 2030, 17.41), (3, 2032, 15.75))
        spare = minimum(sum(sc.Pbar[:, t]) - sum(sc.D[:, yi, t]) for t in findall(sc.stress)) / 1e3
        check(approx(spare, sp, 0.02), @sprintf("%d spare generation at the tightest stress hour %.2f GW", y, spare))
    end
end

sites = load_dc_sites(net)
check(all(sites.scale .== 1.0), "sites keep their real MW (DC_SCALE=false)")
check(isfile(COORD_CSV), "sites placed at their nearest bus (bus_coords.csv found)")
check(all(net.kv[sites.bus] .>= MIN_KV_LOAD) && all(net.area[sites.bus] .== sites.area), "every site on a >= 115 kV bus in its own zone")
lds_all = dc_loads(net, sites; n=0)
@printf("  %d studied loads, %.1f GW requested in 2032\n", length(lds_all), sum(l.L[end] for l in lds_all) / 1e3)
STAGE == 1 && (println("stage 1 done"); exit(0))

println("== stage 2: background demand alone, N-1 secure, every study year")
K0 = lds_all[1:1]
t0 = time()
s0 = evaluate_fixed(net, sc, K0, zeros(1, length(YEARS)), zeros(1, length(YEARS)); tag="background")
@printf("  solved in %.0f s\n", time() - t0)
for (yi, y) in enumerate(YEARS)
    check(s0.yrs[:shed_mwh][yi] < 1.0, @sprintf("%d background shed %.2f MWh/yr (should be 0)", y, s0.yrs[:shed_mwh][yi]))
end
STAGE == 2 && (println("stage 2 done"); exit(0))

println("== stage 3: BZ on $(N_LOADS > 0 ? N_LOADS : length(lds_all)) loads")
N_LOADS == 0 && @warn "N_LOADS=0 runs every load; use e.g. N_LOADS=10 HOUR_STRIDE=12 for a quick test"
lds = dc_loads(net, sites)
t0 = time()
a_bz, f_bz, amax_bz = run_bz(net, sc, lds; draw=1, tag="BZ")
s_bz = evaluate_fixed(net, sc, lds, a_bz, f_bz; tag="BZ eval")
w_bz = sum(r.welfare_M for r in summary_rows("BZ", s_bz, sc, lds; amax=amax_bz))
@printf("  BZ in %.0f s: firm 2032 %.0f MW, SCOPF 2032 %.0f MW, %d loads zeroed, welfare %.1f \$M (sum over years)\n",
        time() - t0, sum(a_bz[:, end]), sum(amax_bz[:, end]), count((amax_bz[:, end] .> 1e-3) .& (a_bz[:, end] .< 1e-3)), w_bz)
check(all(a_bz[:, 1:end-1] .<= a_bz[:, 2:end] .+ 1e-6), "BZ allocations do not fall across years")
check(all((a_bz .< 1e-6) .| (a_bz .>= [l.pclr ? 0.0 : l.theta - 1e-6 for l in lds])), "every nonzero non-PCLR BZ allocation is at least its threshold")
check(sum(s_bz.yrs[:shed_mwh]) < 1.0, "no background shed at the BZ allocation")
STAGE == 3 && (println("stage 3 done"); exit(0))

println("== stage 4: OPT (i), (ii), (iii)")
w = Dict{Symbol,Float64}()
for var in (:i, :ii, :iii)
    t0 = time()
    m = build_opt(net, sc, lds; variant=var)
    st = solve_n1!(m, net, sc, 1:length(YEARS); tag="OPT-$var", relax_first=true)
    s = read_solution(m, net, sc, lds; val=get(m.obj_dict, :report_vals, nothing) === nothing ? value : v -> m[:report_vals][v])
    w[var] = sum(r.welfare_M for r in summary_rows("OPT_$var", s, sc, lds))
    @printf("  OPT-%s %s in %.0f s: firm 2032 %.0f MW, %d loads admitted, upgrades %.0f MW, welfare %.1f \$M\n", var, st,
            time() - t0, sum(s.a[:, end]), round(Int, sum(s.z[:, end])), sum(s.x[:, end]), w[var])
    check(sum(s.yrs[:shed_mwh]) < 1.0, "OPT-$var needs no background shed")
end
tol = 1e-3 * abs(w[:iii]) + 0.1                    # MIP gap and solver tolerance
check(w[:i] <= w[:ii] + tol && w[:ii] <= w[:iii] + tol, "nested: OPT (i) <= (ii) <= (iii)")
check(w[:ii] >= w_bz - tol, "OPT (ii) >= BZ")
println("stage 4 done, all checks passed")
