# run_texas.jl — full Texas study: BZ over tie-breaking draws, OPT (i)-(iii)
#   MODELS=bz,opt1,opt2,opt3  (default all)   RUN_TAG=name of the results folder
#   quick test:  N_LOADS=10 HOUR_STRIDE=12 BZ_DRAWS=2 julia --project=. run_texas.jl
#   baselines:   MODELS=base (no large load, no upgrades: W^0) and MODELS=base3 (no large load, upgrades allowed)
#   re-score BZ: MODELS=bzeval BZ_FROM=results/full_s2 BETA=0.3 evaluates the saved BZ allocations (alloc_BZ_draw<d>.csv)
#                again, without new SCOPFs. BZ's SCOPF values only firm MW, so its allocation does not depend on BETA.
#   split jobs:  MODELS=opt1, then MODELS=opt2 WARM_FROM=results/<tag>/alloc_OPT_i.csv, and so on
#   BZ in parallel jobs: MODELS=bz BZ_FIRST=1 BZ_DRAWS=5, MODELS=bz BZ_FIRST=6 BZ_DRAWS=5, ... (draws are independent;
#   each job writes its own bz_draws/summary/alloc files, tagged with its draw range)

include("batch0.jl")

const MODELS  = split(get(ENV, "MODELS", "bz,opt1,opt2,opt3"), ',')
const BZ_FIRST = parse(Int, get(ENV, "BZ_FIRST", "1"))
const DRAWS   = BZ_FIRST:(BZ_FIRST + BZ_DRAWS - 1)
const BZ_FROM = get(ENV, "BZ_FROM", "")             # bzeval: folder with the saved BZ allocations
const DO_BZ   = "bz" in MODELS || "bzeval" in MODELS
const BZ_EVAL = get(ENV, "BZ_EVAL", "true") == "true"   # false: MODELS=bz only saves allocations; score them with bzeval
const JOB_TAG = join(MODELS, "_") * (DO_BZ ? "_d$(first(DRAWS))-$(last(DRAWS))" : "")   # names this job's output files
const RUN_TAG = get(ENV, "RUN_TAG", "texas_$(CASE_NAME)_n$(N_LOADS)_s$(HOUR_STRIDE)_seed$(SEED)_bat$(BATTERY_AF)")

net   = load_network()
sites = LOADS_SOURCE == "dc" ? load_dc_sites(net) : nothing
sc    = build_scenario(net; sites=sites)
lds   = LOADS_SOURCE == "dc" ? dc_loads(net, sites) : sample_loads(net)
dir = mkpath(joinpath(OUT_DIR, RUN_TAG))
CSV.write(joinpath(dir, "loads.csv"), DataFrame([(k=l.k, bus=net.bus_id[l.bus], area=l.area, Lmax=l.Lmax,
          L2028=l.L[1], L2030=l.L[2], L2032=l.L[3], pclr=l.pclr, theta=l.theta) for l in lds]))

rows = NamedTuple[]
Yall = 1:length(sc.years)
save_summary() = CSV.write(joinpath(dir, "summary_$(JOB_TAG).csv"), DataFrame(rows))   # after each model, keeps partial results

# a, f, z from an alloc_<label>.csv written by write_allocations, as a warm start
function read_alloc_start(file, sc::Scenario, lds)
    al = CSV.read(file, DataFrame)
    K, nY = length(lds), length(sc.years)
    a = zeros(K, nY); f = zeros(K, nY)
    for r in eachrow(al)
        yi = findfirst(==(r.year), sc.years)
        yi === nothing && continue
        a[r.k, yi] = r.a; f[r.k, yi] = r.f
    end
    return (a=a, f=f, z=Float64.(a .+ f .> 1e-3))
end

# ---- baselines: welfare with no large load admitted. W^0 (BASE) has no upgrades; BASE_iii lets OPT (iii)
# build upgrades with every z = 0, so it measures what upgrades are worth to background demand alone ----
if "base" in MODELS
    t0 = time()
    K, nY = length(lds), length(sc.years)
    sol0 = evaluate_fixed(net, sc, lds, zeros(K, nY), zeros(K, nY); tag="BASE")
    append!(rows, summary_rows("BASE", sol0, sc, lds; solve_s=time() - t0))
    @printf("[BASE] welfare %.1f \$M (sum over years), %.0fs\n", sum(r.welfare_M for r in rows if r.model == "BASE"), time() - t0)
    save_summary()
end
if "base3" in MODELS
    t0 = time()
    m0 = build_opt(net, sc, lds; variant=:iii)
    fix_allocation!(m0; z=zeros(length(lds), length(sc.years)))
    st = solve_n1!(m0, net, sc, Yall; tag="BASE-iii")
    if has_values(m0)
        sol0 = read_solution(m0, net, sc, lds)
        append!(rows, summary_rows("BASE_iii", sol0, sc, lds; solve_s=time() - t0))
        @printf("[BASE-iii] status %s, welfare %.1f \$M (sum over years), upgrades %.0f MW in %d, %.0fs\n", st,
                sum(r.welfare_M for r in rows if r.model == "BASE_iii"), sum(sol0.x[:, end]), sc.years[end], time() - t0)
    else
        @printf("[BASE-iii] status %s with no solution\n", st)
    end
    save_summary()
    m0 = nothing; GC.gc()
end

# a, f and the SCOPF allocation amax of one saved BZ draw (alloc_BZ_draw<d>.csv), for bzeval
function read_bz_alloc(file, sc::Scenario, lds)
    al = CSV.read(file, DataFrame)
    K, nY = length(lds), length(sc.years)
    a = zeros(K, nY); f = zeros(K, nY); amax = zeros(K, nY)
    for r in eachrow(al)
        yi = findfirst(==(r.year), sc.years)
        yi === nothing && continue
        a[r.k, yi] = r.a; f[r.k, yi] = r.f; amax[r.k, yi] = r.amax
    end
    return a, f, amax
end

# ---- BZ over tie-breaking draws: one row per draw in bz_draws.csv; the draws with the lowest and
# highest welfare summed over study years go into summary.csv as BZ_min and BZ_max ----
if DO_BZ
    bz = NamedTuple[]; bz_sol = Dict{Int,Any}()
    for d in DRAWS
        t0 = time()
        if "bzeval" in MODELS
            src = joinpath(BZ_FROM, "alloc_BZ_draw$(d).csv")
            isfile(src) || (@printf("[BZ %d] no saved allocation %s, skipped\n", d, src); continue)
            a_bz, f_bz, amax_bz = read_bz_alloc(src, sc, lds)
            if THETA_YEARLY                  # re-apply the rule with the year-by-year threshold
                a_bz, f_bz = bz_rule(amax_bz, lds)
            end
        else
            a_bz, f_bz, amax_bz = run_bz(net, sc, lds; draw=d, tag="BZ $d")
            # save the allocation before the evaluation, so a slow or failed evaluation does not lose the SCOPF work
            K0, nY0 = size(a_bz)
            write_allocations(dir, "BZ_draw$(d)", (a=a_bz, f=f_bz, qavg=zeros(K0, nY0)), sc, lds; amax=amax_bz)
            if !BZ_EVAL
                @printf("[BZ %d] allocation saved, evaluation left to bzeval, %.0fs\n", d, time() - t0); flush(stdout)
                continue
            end
        end
        sol = evaluate_fixed(net, sc, lds, a_bz, f_bz; tag="BZ eval $d")
        rr = summary_rows("BZ", sol, sc, lds; amax=amax_bz, solve_s=time() - t0)
        bz_sol[d] = (sol, amax_bz, time() - t0)
        write_allocations(dir, "BZ_draw$(d)", sol, sc, lds; amax=amax_bz)   # every draw, so its evaluation can be redone
        for r in rr
            push!(bz, (draw=d, year=r.year, firm_GW=r.firm_GW, total_GW=r.total_GW, curt_served_avg_GW=r.curt_served_avg_GW,
                       n_admitted=r.n_admitted, n_zeroed_by_threshold=r.n_zeroed_by_threshold,
                       removed_by_threshold_GW=r.removed_by_threshold_GW, welfare_M=r.welfare_M, shed_MWh=r.shed_MWh,
                       solve_s=r.solve_s))
        end
        CSV.write(joinpath(dir, "bz_draws_d$(first(DRAWS))-$(last(DRAWS)).csv"), DataFrame(bz))
        @printf("[BZ %d] welfare %.1f \$M (sum over years), %.0fs\n", d, sum(r.welfare_M for r in rr), time() - t0)
        flush(stdout)
    end
    bzdf = DataFrame(bz)
    wsum = isempty(bz) ? DataFrame(draw=Int[], w=Float64[]) : combine(groupby(bzdf, :draw), :welfare_M => sum => :w)
    wsum = wsum[.!isnan.(wsum.w), :]                     # a draw whose evaluation failed is left out of min/max
    for (lab, d) in (isempty(wsum) ? () : (("BZ_min", wsum.draw[argmin(wsum.w)]), ("BZ_max", wsum.draw[argmax(wsum.w)])))
        sol, amax_bz, ts = bz_sol[d]
        append!(rows, summary_rows(lab, sol, sc, lds; amax=amax_bz, solve_s=ts))
        write_allocations(dir, "$(lab)_d$(first(DRAWS))-$(last(DRAWS))", sol, sc, lds; amax=amax_bz)
    end
    save_summary()
    bz_sol = nothing; GC.gc()
end

# ---- OPT, nested variants ----
prev, prev_var = nothing, :none
brows = NamedTuple[]
if haskey(ENV, "WARM_FROM")
    prev = read_alloc_start(ENV["WARM_FROM"], sc, lds)
    prev_var = Symbol(basename(ENV["WARM_FROM"]))
end
for (key, var) in (("opt1", :i), ("opt2", :ii), ("opt3", :iii))
    key in MODELS || continue
    t0 = time()
    m = build_opt(net, sc, lds; variant=var)
    # warm start from the previous variant: its allocation is feasible here (f = 0 and x = 0 remain allowed)
    if prev !== nothing
        for k in eachindex(lds), yi in Yall
            set_start_value(m[:a][k, yi], prev.a[k, yi]); set_start_value(m[:f][k, yi], prev.f[k, yi])
            set_start_value(m[:z][k, yi], prev.z[k, yi])
        end
        @printf("[OPT-%s] warm start from %s\n", var, prev_var)
    end
    st = solve_n1!(m, net, sc, Yall; tag="OPT-$var", relax_first=true)
    rv = get(m.obj_dict, :report_vals, nothing)          # set when the result is the start's saved values
    if !has_values(m) && rv === nothing                  # e.g. TIME_LIMIT before any solution: record it and go on
        @printf("[OPT-%s] status %s with no solution after %.0fs; row left NaN\n", var, st, time() - t0)
        push!(rows, [(model="OPT_$var", year=y, firm_GW=NaN, total_GW=NaN, curt_served_avg_GW=NaN, MW_equiv_GW=NaN,
                      n_admitted=0, n_zeroed_by_threshold=0, removed_by_threshold_GW=NaN, cost_M=NaN, welfare_M=NaN,
                      served_value_M=NaN, gen_cost_M=NaN, upg_cost_M=NaN, upg_GW=NaN, shed_MWh=NaN,
                      solve_s=time() - t0) for y in sc.years]...)
        save_summary()
        continue
    end
    val = rv === nothing ? value : (v -> rv[v])
    sol = read_solution(m, net, sc, lds; val=val)
    obj = rv === nothing ? objective_value(m) : value(val, objective_function(m))
    @printf("[OPT-%s] status %s, obj %.4e, %.0fs\n", var, st, obj, time() - t0)
    # optimality certificate: LP relaxation bound, value of the constructed start, final value, Gurobi's bound
    ub = get(m.obj_dict, :lp_bound, NaN)
    bb = get(m.obj_dict, :mip_bound, NaN)
    isnan(bb) && (bb = try objective_bound(m) catch; NaN end)
    get(m.obj_dict, :used_start, false) && @printf("[OPT-%s] result is the constructed start (MILP did not improve it)\n", var)
    push!(brows, (model="OPT_$var", status=string(st), lp_bound=ub, start_obj=get(m.obj_dict, :start_obj, NaN),
                  obj=obj, mip_bound=bb, mip_gap_pct=100 * (bb - obj) / max(abs(obj), 1.0),
                  gap_to_lp_pct=100 * (ub - obj) / max(abs(ub), 1.0)))
    CSV.write(joinpath(dir, "bounds_$(JOB_TAG).csv"), DataFrame(brows))
    append!(rows, summary_rows("OPT_$var", sol, sc, lds; solve_s=time() - t0))
    duals = (var == :iii && rv === nothing) ? cap_duals(m, net, sc, lds, sol.z; tag="OPT-iii duals") : nothing
    write_allocations(dir, "OPT_$var", sol, sc, lds; duals=duals)
    save_summary()
    global prev, prev_var = (a=sol.a, f=sol.f, z=sol.z), var
    m = nothing; GC.gc()                      # free this model before building the next one
end

println("\n", DataFrame(rows))
println("results in $dir")
