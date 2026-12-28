#!/usr/bin/env python3
"""Predict delays with the hybrid LSTM (models/lstm_hybrid.onnx).

Usage: predict_lstm.py TE1.csv out.csv
Hybrid multi-step method, as in the training script: take the last 30 measured delays,
predict 10 steps recursively, then re-anchor on measured delays.
Assumes all delays before a block are known when the block starts.
"""
import sys
from pathlib import Path

import numpy as np
import onnxruntime as ort
import pandas as pd

WINDOW, HORIZON = 30, 10
# Scaling used in training: min and max of TE1.csv (also applied to TR1.csv).
# Keep these fixed, even for other input files.
te1 = pd.read_csv(Path(__file__).resolve().parents[1] / "TE1.csv")["IP Delay (ms)"]
LO, HI = te1.min(), te1.max()

session = ort.InferenceSession(str(Path(__file__).resolve().parents[1] / "models" / "lstm_hybrid.onnx"))
actual = pd.read_csv(sys.argv[1]).iloc[:, 1].to_numpy(float)
z = ((actual - LO) / (HI - LO)).astype(np.float32)

# The first 30 packets have no full window: use the previous measured delay.
pred = np.concatenate(([actual[0]], actual[:-1]))
for start in range(WINDOW, len(actual), HORIZON):
    seq = z[start - WINDOW:start].reshape(1, WINDOW, 1)
    for k in range(start, min(start + HORIZON, len(actual))):
        out = session.run(None, {"input_layer": seq})[0].astype(np.float32)
        pred[k] = out[0, 0] * (HI - LO) + LO
        seq = np.concatenate([seq[:, 1:], out.reshape(1, 1, 1)], axis=1)

err = np.abs(pred - actual)[WINDOW:]
print(f"LSTM 10-step: MAE {err.mean():.3f} ms, max {err.max():.2f} ms")
pd.DataFrame({"Step": range(len(actual)), "Actual (ms)": actual, "Predicted (ms)": pred}).to_csv(
    sys.argv[2], index=False, float_format="%.6f")
