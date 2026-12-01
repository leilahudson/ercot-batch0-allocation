# config.jl — run settings for the Batch Zero allocation study

_env(k, d::String)  = get(ENV, k, d)
_env(k, d::Int)     = parse(Int, get(ENV, k, string(d)))
_env(k, d::Float64) = parse(Float64, get(ENV, k, string(d)))
_env(k, d::Bool)    = lowercase(get(ENV, k, string(d))) == "true"

# solver
const SOLVER      = _env("SOLVER", "highs")        # "gurobi" on ORCD, "highs" for local tests
const THREADS     = _env("THREADS", 8)
const MIP_GAP     = _env("MIP_GAP", 5e-3)          # relative to an objective dominated by background generation cost
const TIME_LIMIT  = _env("TIME_LIMIT", 14400.0)    # s per solve
const MILP_TIME   = _env("MILP_TIME", 10800.0)      # s for OPT's branch and bound. It starts from a feasible solution and the
                                                    # log reports the gap to the LP bound, so a short run is still certified
const START_TIME  = _env("START_TIME", 1200.0)      # s per solve when testing a start candidate, so an infeasible candidate
                                                    # (too many loads forced to their threshold) is dropped quickly
const VERBOSE     = _env("VERBOSE", false)          # solver log on/off
const GRB_NODEFILE = _env("GRB_NODEFILE", 8.0)      # GB of branch-and-bound nodes held in memory before Gurobi writes them to disk (0 = never)
const GRB_METHOD  = _env("GRB_METHOD", -1)          # Gurobi Method for OPT: -1 auto, 1 dual simplex, 2 barrier
const GRB_NUMFOCUS = _env("GRB_NUMFOCUS", 0)        # Gurobi NumericFocus 0-3: higher is slower but more careful (try 2 after NUMERICAL_ERROR)
const GRB_BARHOM  = _env("GRB_BARHOM", -1)          # Gurobi BarHomogeneous: 1 helps barrier on hard or badly scaled LPs
const GRB_CROSSOVER = _env("GRB_CROSSOVER", -1)     # Gurobi Crossover: 0 skips it after barrier (much faster on the big LPs; -1 = Gurobi's choice)

# data
# CASE_NAME picks the network and its inputs:
#   "texas2k"     TAMU Texas2k series25 (2,751 buses) with the TA's 2025 nodal data, built by prep/prepare_texas2k.py
#                 into data/texas2k. Its zones carry ERCOT's real 2025 load, so data center sites keep their real MW.
#   "activsg2000" ACTIVSg2000 (2,000 buses) with EIA-930 zonal shapes (prep/prepare_ercot_inputs.py), sites scaled to the case
const CASE_NAME   = _env("CASE_NAME", "texas2k")
const DATA_DIR    = joinpath(@__DIR__, "data")
const CASE_DIR    = CASE_NAME == "texas2k" ? joinpath(DATA_DIR, "texas2k") : DATA_DIR
const CASE_FILE   = _env("CASE_FILE", CASE_NAME == "texas2k" ? joinpath(CASE_DIR, "Texas2k_series25_2025.m") :
                                                              joinpath(DATA_DIR, "case_ACTIVSg2000.m"))
const PROFILE_CSV = _env("PROFILE_CSV", joinpath(CASE_DIR, "profiles.csv"))              # 3 real 2025 ERCOT days
const GEN_AVAIL_CSV = _env("GEN_AVAIL_CSV", joinpath(CASE_DIR, "gen_avail.csv"))         # optional: hourly factor per generator (rows = profile rows)
const BASE_UPG_CSV = _env("BASE_UPG_CSV", joinpath(CASE_DIR, "base_reinforcement.csv"))  # optional: MW added to branch ratings before the study
const ZONE_CSV    = _env("ZONE_CSV", joinpath(DATA_DIR, "zone_requests.csv"))            # zonal shares, only for LOADS_SOURCE=sample
const DC_CSV      = _env("DC_CSV", joinpath(DATA_DIR, "dc_sites.csv"))                   # ERCOT data center sites (Thomas Lee's data_bundle)
const ZPEAK_CSV   = _env("ZPEAK_CSV", joinpath(DATA_DIR, "zone_peaks_2025.csv"))         # 2025 weather-zone peaks, only for DC_SCALE=true
const COORD_CSV   = _env("COORD_CSV", CASE_NAME == "texas2k" ? joinpath(CASE_DIR, "bus_coords.csv") :
                                                              joinpath(DATA_DIR, "activsg2000_bus_coords.csv"))  # bus_id,lat,lon; optional
const DC_SCALE    = _env("DC_SCALE", CASE_NAME != "texas2k")  # scale site MW by (case zone load / 2025 zone peak)
# Batteries (no storage model): available at BATTERY_AF x Pmax in the hours BATTERY_HOURS names, 0 otherwise.
# "stress" counts them only in stress hours, where they would discharge; "all" counts them in every hour.
# The energy limit is ignored, so a stress block of 3-4 consecutive hours at full output overstates them.
const BATTERY_AF    = _env("BATTERY_AF", 1.0)
const BATTERY_HOURS = _env("BATTERY_HOURS", "stress")
const OUT_DIR     = _env("OUT_DIR", joinpath(@__DIR__, "results"))

# study years and hours
const YEARS       = [2028, 2030, 2032]              # \mathcal Y
const BASE_YEAR   = 2025                            # year of the load data; the case's Pd is taken as each zone's 2025 peak
const GROWTH      = _env("GROWTH", 0.01)            # background demand growth per yr
const HOUR_STRIDE = _env("HOUR_STRIDE", 1)          # keep every k-th hour of each day plus all stress hours; weights reassigned
const STRESS_FRAC = _env("STRESS_FRAC", 0.10)       # \mathcal S = top 10% of net load hours
const HYDRO_AF    = _env("HYDRO_AF", 0.5)           # hydro availability (no profile in the case)
const N_YR        = 8760.0                          # N^yr

# network
const ALPHA       = _env("ALPHA", 1.15)             # \alpha, emergency/normal rating (case has no rateB)
const MIN_KV_LOAD = _env("MIN_KV_LOAD", 115.0)      # large loads sit at buses at or above this kV
const UPG_COST    = _env("UPG_COST", 20_000.0)      # C_l for a median-length line [$/MW-yr], scaled by x_l
const UPG_MAX     = _env("UPG_MAX", 1.0)            # \bar x_l as a share of the normal rating

# large loads
const LOADS_SOURCE = _env("LOADS_SOURCE", "dc")     # "dc": real ERCOT data center sites; "sample": random requests
const N_LOADS     = _env("N_LOADS", 0)              # dc: 0 = every site, n = random subset of n sites (quick tests)
const MIN_SITE_MW = _env("MIN_SITE_MW", 75.0)       # dc: sites with at least this planned MW are studied loads
# dc: put existing data centers at their own buses (true) or leave them inside zone load (false).
# true needs real coordinates (COORD_CSV); at random buses, sites of up to 1 GW land on weak buses and
# the base case cannot serve background demand.
const EXISTING_AT_SITES = _env("EXISTING_AT_SITES", false)
const TOTAL_GW    = _env("TOTAL_GW", 40.0)          # sample only: total studied request in 2032
const P_PCLR      = _env("P_PCLR", 0.3)             # share of loads electing PCLR
const SEED        = _env("SEED", 1)
const THRESH_MW   = 100.0                           # \theta_k rule (ERCOT comments, May 2026)
const THRESH_SHR  = 0.9
const THETA_YEARLY = _env("THETA_YEARLY", false)    # true: threshold from each year's request, as in PGRR145 9.3.2(7)

# Batch Zero rule (bz.jl)
const BZ_DRAWS    = _env("BZ_DRAWS", 20)            # tie-breaking draws
const BZ_TIE      = _env("BZ_TIE", 1e-3)            # w_k uniform on [0, BZ_TIE], load k valued at v_k (1 + w_k)

# economics (objective)
const V_FIRM      = _env("V_FIRM", 1.0e6)           # v_k [$/MW-yr], equal for all loads
const BETA        = _env("BETA", 0.7)               # \beta
const DELTA       = Dict(2028 => 1.0, 2030 => 1.0, 2032 => 1.0)   # \delta_y
# Background shed is a slack that is not part of the model in the proposal; it should be 0 in every run. The penalties must be
# large: one MW shed at the right bus can relieve a binding line enough to admit 100+ MW of load,
# so a weak penalty lets the model trade background demand for large load.
const VOLL        = _env("VOLL", 1.0e6)             # [$/MWh]
const BZ_SHED     = _env("BZ_SHED", false)          # shed slack in BZ's SCOPF; not needed (a = 0 is always feasible) and its VOLL causes NUMERICAL_ERROR
const EVAL_VOLL   = _env("EVAL_VOLL", 1.0e4)        # [$/MWh] shed penalty when evaluating a fixed allocation; only has to exceed gen cost and beta*v/8760
const OPT_SHED    = _env("OPT_SHED", false)         # shed slack in OPT; off saves ~40% of OPT's variables

# N-1 constraint generation 
const N1_TOL      = _env("N1_TOL", 0.01)            # MW, violation tolerance (keep small)
const N1_MAXCUTS  = _env("N1_MAXCUTS", 20000)       # cuts added per round (5000 was hit in the first rounds on the full case)
const N1_ROUNDS   = _env("N1_ROUNDS", 30)
const N1_ON       = _env("N1_ON", true)             # false = intact limits only (debugging)
const N1_LOG      = _env("N1_LOG", false)           # print every cut round
# MILP stage: N-1 cuts as lazy constraints inside one branch-and-bound (Gurobi, GLPK). Without it each
# MILP round is a full re-solve, and on the full case each one ran into TIME_LIMIT.
const N1_LAZY     = _env("N1_LAZY", true)
