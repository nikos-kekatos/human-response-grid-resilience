#!/bin/bash
# Downloads the IEEE PES European Low Voltage Test Feeder and extracts its 100 household load profiles
# into data/ieee_eulv/profiles (1-min, 1,440 points, column mult in kW).
set -e
cd "$(dirname "$0")/ieee_eulv"
URL="https://cmte.ieee.org/pes-testfeeders/wp-content/uploads/sites/167/2017/08/European_LV_Test_Feeder_v2.zip"
[ -f European_LV_Test_Feeder_v2.zip ] || curl -L -o European_LV_Test_Feeder_v2.zip "$URL"
mkdir -p profiles
unzip -j -o European_LV_Test_Feeder_v2.zip "European_LV_CSV/Load Profiles/Load_profile_*.csv" -d profiles >/dev/null
ls profiles | wc -l
