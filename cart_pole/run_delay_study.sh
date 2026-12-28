#!/usr/bin/env bash
# Build simulate-delay-comp, prepare the delay traces and run the complete delay-compensation study.
#
# Usage: bash run_delay_study.sh [delay file]        (default: TE1.csv)
#
# Requirements: g++, Boost headers (libboost-dev), Python 3 with numpy, pandas, matplotlib.
set -euo pipefail
cd "$(dirname "$0")"

INPUT="${1:-TE1.csv}"

echo "== 1/3 Building src/build/simulate-delay-comp"
mkdir -p src/build
g++ -O2 -std=c++17 -o src/build/simulate-delay-comp \
    src/apps/simulate-delay-comp.cc \
    src/controller/delay_compensation.cc \
    src/inverted_pendulum/inverted_pendulum.cc

echo "== 2/3 Preparing delay traces from $INPUT"
mkdir -p results
python3 scripts/predict_lstm.py "$INPUT" results/lstm_predictions.csv
python3 scripts/prepare_delay_trace.py results/lstm_predictions.csv results/traces

echo "== 3/3 Running the study"
python3 scripts/run_delay_study.py --traces results/traces --out results > /dev/null

echo
cat results/summary.md
echo "Tables: results/summary.md   Plots: results/fig*.png   State traces: results/states/"
