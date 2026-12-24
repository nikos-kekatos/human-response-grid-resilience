# Data used by the CPSS feeder study

- `ieee_eulv/`: IEEE PES European Low Voltage Test Feeder v2. Run `./fetch_data.sh` to download it and extract the 100
  household load profiles (1-min, 1,440 points, column `mult` in kW) into `ieee_eulv/profiles/`. Source URL in
  `ieee_eulv/SOURCE.txt`.
  The feeder documentation does not state how the profiles were obtained; the paper calls them "published household
  profiles".
- `norway_sintef/Dataset1_EV_charging_reports.csv`: residential EV charging sessions from Norwegian apartment
  garages (Sorensen et al. 2021, Mendeley Data doi:10.17632/jbks2rcwyj.2, CC BY 4.0). Details in
  `norway_sintef/SOURCE.md`.
- The IEEE 33-bus feeder data come from pandapower (`pandapower.networks.case33bw`).
