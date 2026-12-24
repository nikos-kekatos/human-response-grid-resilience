#!/bin/bash
# Without arguments: fast check from the stored results. With --full: regenerates every results file that the paper cites, then RESULTS_E2_E6.md and the figures.
# CPSS_JOBS sets the worker count (default 4). Total runtime several hours on 4 workers.
# Inputs: ../data/ieee_eulv (IEEE European LV test feeder profiles) and the SINTEF EV sessions
# (Dataset1_EV_charging_reports.csv, Sorensen et al. 2021; see ../data/README.md).
set -e
cd "$(dirname "$0")"
if [ "$1" != "--full" ]; then
  # Fast check: rebuild the summary tables and figures from the stored results and compare the tables.
  python3 summarize_results.py > /tmp/RESULTS_E2_E6.check.md
  diff -q /tmp/RESULTS_E2_E6.check.md ../results/RESULTS_E2_E6.md && echo "summary tables match the stored results"
  mkdir -p ../figures && python3 figures.py && echo "figures written to ../figures"
  exit 0
fi
[ -d ../data/ieee_eulv/profiles ] || ../data/fetch_data.sh
mkdir -p ../results/logs
run() { echo "== $*"; python3 -u "$@" > "../results/logs/$(echo "$*" | tr ' /=' '___').log" 2>&1; }
python3 grid.py > ../results/grid_validate.txt          # solver vs pandapower Newton-Raphson
run e1_validation.py                 # e1_main.json
run e1_post.py                       # e1_main.json: mean-field predictions with the AC critical increment
run e1_validation.py 900 5400        # e1_900_5400.json
run e2_riskmap.py grid               # e2_grid.json
run e2_riskmap.py evherd             # e2_grid.json (EV and herding sections)
run e2_riskmap.py sobol              # e2_sobol.json
run e3_race.py                       # e3_race.json
python3 prop3_eval.py                # prop3_eval.json (light)
python3 acting_share.py              # acting_share.json (light)
run e4_hidden.py                     # e4_hidden.json
python3 prop4_eval.py                # prop4_eval.json (light, needs e4_hidden.json)
run e5_detection.py t0               # e5_detection_t0.json (paper)
python3 e5_budget.py                 # e5_budget.txt
run e6_compound.py                   # e6_compound.json
run e6_timing.py                     # e6_timing.json
run e6_seq_t0.py                     # e6_t0_extra.json
run robust_ops.py                    # robust_ops.json
CPSS_VPLAN=0.96 python3 -u robust_plan.py > ../results/logs/robust_plan_096.log 2>&1   # e2_plan_0.960.json
CPSS_VPLAN=0.97 python3 -u robust_plan.py > ../results/logs/robust_plan_097.log 2>&1   # e2_plan_0.970.json
run robust3.py                       # robust3.json
run robust4.py                       # robust4.json
run robust5.py                       # robust5.json
run robust6.py                       # robust6.json
run robust7.py                       # robust7.json
python3 summarize_results.py > ../results/RESULTS_E2_E6.md   # RESULTS.md (calibration, E1 1a/1b) was assembled by hand from e1_main.json and calib_*.json
python3 figures.py
echo ALLDONE
