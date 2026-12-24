# Stochastic hybrid automata of human response on a distribution feeder

Code, input data and results for the paper "Modeling Delayed Human Responses in Distribution Grid
Resilience Using Stochastic Hybrid Automata".

Each customer of the IEEE 33-bus feeder is a stochastic hybrid automaton (exposure, belief, delayed action,
corrections, theft and inverter overrides). An information source and a delayed, error-prone operator complete the
human layer, which is coupled to a time-series AC power flow with volt-var control, protection and cold-load pickup.
Probabilities are estimated by statistical model checking with Wilson intervals.

## Layout

| Folder | Content |
|---|---|
| `code/` | Simulator (`cpss.py`, `grid.py`, `common.py`), one script per experiment (`e1_*` to `e6_*`), mean-field checks (`prop3_eval.py`, `prop3_table.py`, `prop4_eval.py`, `acting_share.py`, `e3_mf_pred.py`, `mf_validation_table.py`, `mf_common_configs.py`), incremental and weighted analyses (`e4_increment.py`, `e6_weighted.py`), robustness analyses (`robust*.py`), summary and figures (`figures.py` for PDF plots, `figures_tikz.py` for the pgfplots sources) |
| `data/` | Input data and their sources (`data/README.md`) |
| `results/` | Every results file that the paper cites; `RESULTS.md` (calibration, E1) and `RESULTS_E2_E6.md` (E2 to E6 and the robustness analyses) |

## Reproduce

```bash
pip install -r code/requirements.txt
./code/reproduce.sh          # fast check: rebuilds the summary tables and figures from the stored results
./code/reproduce.sh --full   # downloads the feeder profiles and reruns every experiment (several hours, 4 workers)
```

`CPSS_JOBS` sets the number of worker processes (default 4). Seeds are fixed in the scripts.

## Data

- IEEE PES European Low Voltage Test Feeder household profiles, downloaded by `data/fetch_data.sh`.
- Residential EV charging sessions of Sørensen et al. (2021), Mendeley Data, doi:10.17632/jbks2rcwyj.2, CC BY 4.0.
- IEEE 33-bus feeder from pandapower (`case33bw`).

## Licence

MIT (code). The EV charging data keep their CC BY 4.0 licence.
