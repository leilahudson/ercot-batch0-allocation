#!/bin/bash
# Rebuild every table and figure of the final report from the saved results (no solver needed).
#   bash post/make_tables.sh
set -euo pipefail
cd "$(dirname "$0")/.."
# main study (Table 1, Figure 1, year split, where the MW go)
python3 post/summarize.py results/full_s2_ty --base-from results/full_s2
python3 post/year_split.py results/full_s2_ty
python3 post/where_mw.py results/full_s2_ty
# sensitivity (Table 3); W0 does not depend on the threshold, so it comes from the matching earlier folder
for af in 0.5 0; do python3 post/summarize.py results/full_s2_ty_bat$af --base-from results/full_s2_bat$af; done
for b in 0.5 0.3; do python3 post/summarize.py results/full_s2_ty_beta$b --base-from results/full_s2; done
for c in 2e5 5e5 1e6; do python3 post/summarize.py results/full_s2_ty_C$c --base-from results/full_s2_C$c; done
python3 post/sens_table.py
