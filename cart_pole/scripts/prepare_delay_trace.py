#!/usr/bin/env python3
"""
Prepare delay traces for simulate-delay-comp from a measured 5G IP-delay series.

Input : CSV with one delay per packet, either
          SN,IP Delay (ms)                      (raw measurement, e.g. the LSTM test set), or
          Step,Actual (ms),Predicted (ms)       (measurement + your own predictions)
Output: <outdir>/trace_<name>.csv with columns  Step,Actual (ms),Predicted (ms)
        <outdir>/packets_actual.csv             packet trace for the original simulate-event_queue

If the input has no prediction column, several *causal* predictors are generated. Each of them
uses only delays of packets that were sent earlier, so the controller never sees the delay of the
packet it is currently computing a control value for:

  persistence  Predicted[k] = Actual[k-1]            (one-step-ahead, needs delay feedback)
  recursive    free-running sawtooth with fixed period and slope, started from the first 40
               samples only. This imitates the *recursive* LSTM of LSTM_Autoregressive.ipynb,
               which drifts out of phase with the measurement (mean abs. error ~1.5 ms).
  constant     Predicted[k] = 19 ms                  (no prediction, a configured nominal delay)
  oracle       Predicted[k] = Actual[k]              (LEAKS the actual delay: reference only)
"""
import argparse
import os

import numpy as np
import pandas as pd


def recursive_sawtooth(actual, warmup=40, period=80, nominal_top=21.2):
    """Free-running sawtooth predictor: sees only the first `warmup` samples."""
    slope = np.median(np.diff(actual[:warmup]))
    pred = np.empty_like(actual)
    pred[:warmup] = np.concatenate(([actual[0]], actual[: warmup - 1]))  # persistence during warm-up
    # Phase from the warm-up window: samples since the last upward jump.
    jumps = np.where(np.diff(actual[:warmup]) > 2.0)[0]
    if len(jumps):
        phase = warmup - 1 - (jumps[-1] + 1)
    else:
        phase = int(round((nominal_top - actual[warmup - 1]) / -slope))
    for k in range(warmup, len(actual)):
        phase = (phase + 1) % period
        pred[k] = nominal_top + slope * phase
    return pred


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input")
    ap.add_argument("outdir")
    ap.add_argument("--period", type=float, default=0.02, help="sampling period of the plant [s]")
    args = ap.parse_args()

    df = pd.read_csv(args.input)
    actual = df.iloc[:, 1].to_numpy(dtype=float)
    steps = np.arange(len(actual))
    os.makedirs(args.outdir, exist_ok=True)

    predictors = {}
    if df.shape[1] >= 3:
        predictors["user"] = df.iloc[:, 2].to_numpy(dtype=float)
    if True:  # baselines are always generated for comparison
        predictors["persistence"] = np.concatenate(([19.0], actual[:-1]))
        predictors["recursive"] = recursive_sawtooth(actual)
        predictors["constant"] = np.full_like(actual, 19.0)
    predictors["oracle"] = actual.copy()

    print(f"{len(actual)} packets, actual delay {actual.min():.2f} .. {actual.max():.2f} ms (mean {actual.mean():.2f} ms)")
    print(f"{'predictor':<12} {'MAE [ms]':>9} {'p95 [ms]':>9} {'max [ms]':>9}")
    for name, pred in predictors.items():
        err = np.abs(pred - actual)
        print(f"{name:<12} {err.mean():9.3f} {np.percentile(err, 95):9.3f} {err.max():9.3f}")
        pd.DataFrame({"Step": steps, "Actual (ms)": actual, "Predicted (ms)": pred}).to_csv(
            os.path.join(args.outdir, f"trace_{name}.csv"), index=False, float_format="%.6f"
        )

    # Packet trace in the repository's native format (pctNumber,rcvdTime,sendTime).
    send = steps * args.period
    pd.DataFrame({"pctNumber": steps, "rcvdTime": send + actual * 1e-3, "sendTime": send}).to_csv(
        os.path.join(args.outdir, "packets_actual.csv"), index=False, float_format="%.9f"
    )


if __name__ == "__main__":
    main()
