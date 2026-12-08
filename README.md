# ERCOT Batch Zero allocation

15.S09 project, MIT, Fall 2026.

Repository has the code, data and results. It compares ERCOT's Batch Zero rule (BZ)
with an optimization model (OPT) for dividing transmission capacity among large loads on the same network.

- **BZ**, ERCOT's Batch Zero procedure as modeled here. For each study year a security-constrained OPF
  (an LP) allocates firm MW to all studied loads at once. Then, in PGRR145's order, each year is lowered
  to the smallest allocation in any later year, and a load below its threshold in some year (100 MW, or
  90% of that year's request if the request is 100 MW or less) is set to zero in that year and every
  earlier year, with no reallocation. A PCLR is exempt and gets the rest of its request as curtailable
  MW. ERCOT does not publish the SCOPF objective or tie rule, so ties are broken with small random
  weights, one set per BZ draw.
- **OPT**, an optimization model that chooses firm MW, curtailable MW (PCLRs only) and line upgrades
  for all loads at once, N-1 secure, with the threshold inside the optimization. Three versions,
  (i) firm only, (ii) adds curtailable MW, (iii) adds upgrades.

## Files

- `config.jl` – settings, each can be overridden with an environment variable of the same name
- `batch0.jl` – loads everything, included by the run script
- `network.jl` – MATPOWER reader, PTDF and LODF
- `scenario.jl` – representative hours and large-load requests
- `model.jl` – OPT model and N-1 constraint generation
- `bz.jl` – BZ rule
- `metrics.jl` – welfare and output tables
- `run_texas.jl` – the Texas study; `MODELS` picks what it solves (see Running the study)
- `run_toy.jl` – the 3-bus toy example from the proposal (not part of the final report)
- `prep/prepare_texas2k.py` – builds `data/texas2k` from the TA's files
- `post/` – tables and figures from saved results, no solver needed (see Reproducing the final report)
- `*.sh`, `run.sbatch` – SLURM submission scripts for MIT ORCD

## Run

Requires Julia 1.12. The toy example runs with HiGHS.

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. run_toy.jl
```

With Gurobi, install Gurobi.jl in your environment (it needs a license) and run with `SOLVER=gurobi`.

The toy writes `results/toy/summary.csv` (Table 1 of the proposal), `results/toy/bz_draws.csv`
(one row per BZ tie-breaking draw) and `results/toy/upgrade_cost_sweep.csv`.

## Texas data

The Texas study runs on the TAMU Texas2k series25 case (2,751 buses, 5,344 branches, 1,099 generators)
with 2025 hourly nodal demand and wind, solar and hydro factors provided by the 15.S09 TA. `data/texas2k`
holds everything the model reads, built from the TA's files by

```
python3 prep/prepare_texas2k.py --src /path/to/ta_data
```

which needs numpy, pandas and scipy. It writes

- `Texas2k_series25_2025.m`, the case
- `profiles.csv`, the 72 representative hours (summer peak day 2025-08-18, winter peak day 2025-02-20,
  spring day with the lowest net load 2025-03-04) with each zone's load relative to its case Pd
- `gen_avail.csv`, the hourly availability of every generator
- `bus_coords.csv`, bus latitude and longitude, used to put each data center at its nearest bus
- `base_reinforcement.csv`, the rating added to 73 branches before the study. Without it the case cannot
  serve its own background demand N-1 secure (shed in 48 of the 72 hours at 2025 load). The script finds the
  least-cost increase, at the model's $C_\ell$, that makes 2032 background demand N-1 secure in every hour.

The TA's full-year hourly files are not in the repo (the demand file alone is over GitHub's 100 MB limit).
`CASE_NAME=activsg2000` runs the earlier ACTIVSg2000 setup.

Batteries have no storage model. They count at full output (`BATTERY_AF=1`) in stress hours only
(`BATTERY_HOURS=stress`) and are off in every other hour.

## Testing the Texas setup

`test_texas.jl` checks the setup in stages, each including the ones before it, and stops at the first failed check.

```
STAGE=1 julia --project=. test_texas.jl                                        # data, no solver
STAGE=2 SOLVER=gurobi julia --project=. test_texas.jl                          # background demand is N-1 secure
STAGE=4 N_LOADS=10 HOUR_STRIDE=12 SOLVER=gurobi julia --project=. test_texas.jl  # BZ and OPT on a small instance
```

## Running the study

All runs use 39 of the 72 hours (`HOUR_STRIDE=2`, every second hour plus all stress hours) and Gurobi's barrier
method without crossover (`GRB_METHOD=2 GRB_NUMFOCUS=2 GRB_BARHOM=1 GRB_CROSSOVER=0`); the default method returns
`NUMERICAL_ERROR` on these LPs. `run.sbatch` runs `run_texas.jl`; `MODELS` picks what it solves:

- `base`: no large load and no upgrades, the welfare baseline $W^0$; `base3`: no large load, upgrades allowed
- `bz`: BZ draws `BZ_FIRST` to `BZ_FIRST + BZ_DRAWS - 1` (SCOPF allocation and evaluation)
- `bzeval`: re-applies the BZ rule to saved SCOPF allocations from `BZ_FROM` and evaluates them
- `opt1`, `opt2`, `opt3`: OPT (i), (ii), (iii); `WARM_FROM` warm-starts from an earlier allocation

`THETA_YEARLY=true` sets the threshold from each year's request, as PGRR145 9.3.2(7) states. All results in
the final report use it. The folders without `_ty` used the earlier rule (threshold from each load's
largest request) and are kept for the robustness check in Section 6 of the report.

Scripts, in the order they were used:

- `submit_runs.sh baseline|battery|upgcost`: the earlier-rule runs (`results/full_s2`, `full_s2_bat*`,
  `full_s2_beta*`, `full_s2_C*`), including the 20 BZ SCOPF allocations that later runs re-use
- `submit_ty.sh`: the main study with `THETA_YEARLY=true` into `results/full_s2_ty` (OPT (i)-(iii) and
  20 BZ evaluations of the saved SCOPF allocations; the SCOPF does not depend on the threshold)
- `submit_sens_ty.sh battery|beta|upgcost|all`: the sensitivity runs with `THETA_YEARLY=true` into
  `results/full_s2_ty_*`
- `rescue_evals.sh`: resubmits BZ evaluations that timed out or ended without a solution

## Reproducing the final report

Every table and figure of the report is rebuilt from the saved results in `results/` by

```
bash post/make_tables.sh
```

which needs Python 3 with pandas and matplotlib, and no solver. It writes:

| Report | File |
|---|---|
| Table 1, main results | `results/full_s2_ty/main_table.csv` and `.tex` |
| Figure 1, BZ draws against OPT | `results/full_s2_ty/bz_draws_main.pdf` (one panel), `bz_draws.pdf` (with zoom); data in `bz_draws_all.csv` |
| Share of the gap by year | `results/full_s2_ty/year_split.csv` |
| Loads zeroed, BZ firm and curtailable GW by year | `results/full_s2_ty/bz_by_year.csv` |
| Where the MW go (by zone, zeroed loads, PCLR service) | `results/full_s2_ty/where_by_zone.csv` and the other files `post/where_mw.py` writes |
| Table 2, sensitivity | `results/sensitivity_ty.csv`, from the eight `results/full_s2_ty*` folders |

The three-bus toy example from the proposal is not in the final report. `julia --project=. run_toy.jl` still reproduces it in `results/toy/` (see Run above).

$\Delta W = W - W^0$, where $W^0$ (model `BASE`) is welfare with no large load and no upgrades. $W^0$ does
not depend on the threshold, so the `_ty` folders take it from the matching earlier-rule folder
(`--base-from` in `make_tables.sh`).

To rerun the optimization itself, use the scripts above on a cluster with Gurobi. On ORCD an OPT job takes
3 to 6 hours with 16 cores and up to 110 GB, a BZ allocation 30 to 60 minutes, and a BZ evaluation from 30
minutes to about 21 hours.

