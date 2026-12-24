#!/bin/bash

set -e  # Exit immediately if a command fails (non-zero exit status)

python3 main.py -c 1 -r1 50.0 -d  0 -r2 50.0 -np 1e7
python3 main.py -c 1 -r1 47.5 -d  5 -r2 47.5 -np 1e7
python3 main.py -c 1 -r1 45.0 -d 10 -r2 45.0 -np 1e7
python3 main.py -c 1 -r1 42.5 -d 15 -r2 42.5 -np 1e7
python3 main.py -c 1 -r1 40.0 -d 20 -r2 40.0 -np 1e7
python3 main.py -c 1 -r1 37.5 -d 25 -r2 37.5 -np 1e7
python3 main.py -c 1 -r1 35.0 -d 30 -r2 35.0 -np 1e7
python3 main.py -c 1 -r1 32.5 -d 35 -r2 32.5 -np 1e7
python3 main.py -c 1 -r1 30.0 -d 40 -r2 30.0 -np 1e7
python3 main.py -c 1 -r1 27.5 -d 45 -r2 27.5 -np 1e7
python3 main.py -c 1 -r1 25.0 -d 50 -r2 25.0 -np 1e7
python3 ppx_csv.py
python3 ppx_dashboard.py
python3 ppx_plot.py
python3 ppx_rotary.py -c 1

echo "All simulations complete."
