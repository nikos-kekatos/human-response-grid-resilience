# E4 incremental risk of the rumour under hidden behaviour (100 paired days per configuration)

Event: outage rumour, seed reach 0.4, belief 0.4 (as E4). Pairs share the seed (common random numbers).
Delta P_v = P(viol | rumour, hidden) - P(viol | no rumour, hidden), 95% paired Newcombe-Wilson interval. Share due to rumour = Delta P_v / P(viol | rumour). Viol min = mean minutes with feeder minimum below 0.95 pu; Delta viol min with 95% paired bootstrap interval. Counts reproduce e4_hidden.json: yes.

| family | configuration | k rumour /100 | k no rumour /100 | Delta P_v [95% CI] | share due to rumour | viol min rumour | viol min no rumour | Delta viol min [95% CI] |
|---|---|---|---|---|---|---|---|---|
| theft | all 0.00 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 73.5 | 0.0 | 73.5 [70.3, 76.7] |
| theft | all 0.05 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 82.2 | 0.0 | 82.2 [79.7, 84.8] |
| theft | all 0.10 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 91.3 | 0.0 | 91.3 [88.0, 94.7] |
| theft | all 0.20 | 100 | 9 | 0.91 [0.83, 0.95] | 91% | 111.3 | 0.3 | 111.0 [107.6, 114.5] |
| theft | end 0.05 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 91.2 | 0.0 | 91.2 [88.6, 93.8] |
| theft | end 0.10 | 100 | 11 | 0.89 [0.81, 0.94] | 89% | 110.4 | 0.3 | 110.1 [106.5, 113.4] |
| theft | end 0.20 | 100 | 94 | 0.06 [0.01, 0.12] | 6% | 159.0 | 15.2 | 143.9 [141.3, 146.6] |
| theft | near 0.05 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 75.6 | 0.0 | 75.6 [72.9, 78.3] |
| theft | near 0.10 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 75.5 | 0.0 | 75.5 [72.2, 78.6] |
| theft | near 0.20 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 79.1 | 0.0 | 79.1 [75.7, 82.2] |
| override | PV 0.2, override 0.00 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 71.7 | 0.0 | 71.7 [68.9, 74.6] |
| override | PV 0.2, override 0.15 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 81.1 | 0.0 | 81.1 [78.4, 83.9] |
| override | PV 0.2, override 0.30 | 100 | 2 | 0.98 [0.92, 0.99] | 98% | 89.6 | 0.0 | 89.5 [86.8, 92.3] |
| override | PV 0.2, override 0.60 | 100 | 3 | 0.97 [0.90, 0.99] | 97% | 106.0 | 0.2 | 105.8 [103.0, 108.7] |
| override | PV 0.2, override 1.00 | 100 | 29 | 0.71 [0.61, 0.79] | 71% | 130.5 | 2.1 | 128.4 [125.5, 131.2] |
| override | PV 0.4, override 0.00 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 68.6 | 0.0 | 68.6 [66.5, 70.6] |
| override | PV 0.4, override 0.15 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 78.7 | 0.0 | 78.7 [76.3, 81.2] |
| override | PV 0.4, override 0.30 | 100 | 3 | 0.97 [0.90, 0.99] | 97% | 93.0 | 0.1 | 92.9 [90.3, 95.7] |
| override | PV 0.4, override 0.60 | 100 | 22 | 0.78 [0.68, 0.85] | 78% | 126.6 | 1.0 | 125.6 [122.6, 128.5] |
| override | PV 0.4, override 1.00 | 100 | 95 | 0.05 [0.00, 0.11] | 5% | 168.4 | 22.5 | 145.9 [142.6, 149.1] |
| cap_override | 0.00 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 72.5 | 0.0 | 72.5 [69.9, 75.2] |
| cap_override | 0.25 | 100 | 0 | 1.00 [0.95, 1.00] | 100% | 73.5 | 0.0 | 73.5 [70.9, 76.2] |
| cap_override | 0.50 | 100 | 2 | 0.98 [0.92, 0.99] | 98% | 74.3 | 0.1 | 74.2 [71.6, 77.0] |
