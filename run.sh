#!/bin/sh
set -e
gcc -O2 -o main main.c -lm
nice -n 10 ./main > results.csv
python3 verify.py
nice -n 10 python3 compare_theorem2.py --n 400000 --seed 42
