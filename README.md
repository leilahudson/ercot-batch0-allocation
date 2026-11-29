# ERCOT Batch Zero allocation

15.S09 project, MIT, Fall 2026.

How should constrained transmission headroom be divided among competing large loads in ERCOT's
Batch Zero? This repo compares two allocations on the same network.

- **BZ**, ERCOT's Batch Zero procedure as we model it. A security-constrained OPF allocates MW to all
  studied loads at once, then allocations below the 100 MW threshold are set to zero with no
  reallocation. A PCLR keeps the rest of its request as curtailable MW. ERCOT does not publish the
  SCOPF objective, so ties are broken with small random weights over `BZ_DRAWS` draws.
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
- `run_toy.jl` – the 3-bus example in the proposal

## Run

Julia 1.12. HiGHS is enough for the toy.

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

which takes about 4 minutes and needs numpy, pandas and scipy. It writes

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
- `bz`: BZ draws `BZ_FIRST` to `BZ_FIRST + BZ_DRAWS - 1` (the 20 draws run as 10 parallel jobs)
- `opt1`, `opt2`, `opt3`: OPT (i), (ii), (iii); `WARM_FROM` warm-starts from an earlier allocation

`submit_runs.sh baseline|battery|upgcost` submits the baseline and the sensitivity runs.
`python3 post/summarize.py results/full_s2 [more run folders]` merges the jobs' files into `main_table.csv/.tex`
(with $\Delta W = W - W^0$), `bz_draws_all.csv` and `bz_draws.pdf` in each folder, and `results/sensitivity.csv/.tex`.

