#!/bin/bash

set -e  # Exit immediately if a command fails (non-zero exit status)

python3 main.py -c 2 -r1 100.0 -d   0 -r2 100.0 -np 1e6
python3 main.py -c 2 -r1  97.5 -d   5 -r2  97.5 -np 1e6
python3 main.py -c 2 -r1  95.0 -d  10 -r2  95.0 -np 1e6
python3 main.py -c 2 -r1  92.5 -d  15 -r2  92.5 -np 1e6
python3 main.py -c 2 -r1  90.0 -d  20 -r2  90.0 -np 1e6
python3 main.py -c 2 -r1  87.5 -d  25 -r2  87.5 -np 1e7
python3 main.py -c 2 -r1  85.0 -d  30 -r2  85.0 -np 1e7
python3 main.py -c 2 -r1  82.5 -d  35 -r2  82.5 -np 1e7
python3 main.py -c 2 -r1  80.0 -d  40 -r2  80.0 -np 1e7
python3 main.py -c 2 -r1  77.5 -d  45 -r2  77.5 -np 1e8
python3 main.py -c 2 -r1  75.0 -d  50 -r2  75.0 -np 1e8
python3 main.py -c 2 -r1  72.5 -d  55 -r2  72.5 -np 1e8
python3 main.py -c 2 -r1  70.0 -d  60 -r2  70.0 -np 1e8
python3 main.py -c 2 -r1  67.5 -d  65 -r2  67.5 -np 1e8
python3 main.py -c 2 -r1  65.0 -d  70 -r2  65.0 -np 1e8
# python3 main.py -c 2 -r1  62.5 -d  75 -r2  62.5 -np 1e7
# python3 main.py -c 2 -r1  60.0 -d  80 -r2  60.0 -np 1e7
# python3 main.py -c 2 -r1  57.5 -d  85 -r2  57.5 -np 1e7
# python3 main.py -c 2 -r1  55.0 -d  90 -r2  55.0 -np 1e7
# python3 main.py -c 2 -r1  52.5 -d  95 -r2  52.5 -np 1e7
# python3 main.py -c 2 -r1  50.0 -d 100 -r2  50.0 -np 1e7
python3 ppx_csv.py
python3 ppx_dashboard.py
python3 ppx_plot.py
python3 ppx_rotary.py -c 2

echo "All simulations complete."
