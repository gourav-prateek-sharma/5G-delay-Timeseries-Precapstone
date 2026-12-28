#!/usr/bin/env python3
"""
Delay-compensation study for the networked inverted pendulum.

Runs src/build/simulate-delay-comp on one measured delay trace with
  * the uncompensated LQR of the repository (baseline),
  * technique 1: state predictor + LQR,
  * technique 2: delay-augmented, gain-scheduled discrete LQR,
  * technique 3: Kalman filter + state predictor + LQR,
and writes summary tables (Markdown + CSV), state traces and plots to the output directory.

In every run the plant is driven by the "Actual (ms)" column and the controller only gets the
"Predicted (ms)" column of the trace.

Usage:
  python3 scripts/prepare_delay_trace.py delay.csv results/traces
  python3 scripts/run_delay_study.py --traces results/traces --out results
"""
import argparse
import json
import os
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BINARY = os.path.join(HERE, "..", "src", "build", "simulate-delay-comp")

CONTROLLERS = ["none", "predictor", "augmented", "kalman"]
LABEL = {
    "none": "Uncompensated LQR (baseline)",
    "predictor": "T1: state predictor + LQR",
    "augmented": "T2: delay-augmented LQR",
    "kalman": "T3: Kalman filter + predictor + LQR",
}
# Fixed colour per controller (entity), never per rank.
COLOR = {"none": "#257de0", "predictor": "#f47230", "augmented": "#00b894", "kalman": "#f2a600"}
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"

# Scenario shared by all runs
ANGLE0 = 0.1      # initial pole angle [rad]
FALL = 0.2        # fall threshold [rad]
KICK = 2.0        # disturbance pulses on the cart [N], 50 ms, every 5 s from t = 10 s, alternating sign
NOISE = 0.002     # angle noise std. dev. [rad] in the noisy scenario


def run(trace, controller, scale=1.0, kick=KICK, noise=0.0, states=None):
    cmd = [BINARY, "-i", trace, "-c", controller, "-s", str(scale), "-a", str(ANGLE0), "-f", str(FALL),
           "-w", str(kick), "-n", str(noise), "-D", "50"]
    if states:
        cmd += ["-o", states]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return json.loads(out)


def fmt_row(label, r):
    settle = "-" if r["settling_time_s"] is None else f"{r['settling_time_s']:.2f}"
    survived = "fell" if r["fallen"] else "upright"
    return (f"| {label} | {survived} | {r['survival_time_s']:.2f} / {r['duration_s']:.0f} | {r['max_phi_deg']:.2f} | "
            f"{r['max_phi_after_settle_deg']:.2f} | {settle} | {r['control_effort_N2s']:.1f} | {r['peak_force_N']:.1f} |")


TABLE_HEAD = ("| Controller | Result | Survival time [s] | Max pole angle [deg] | Max angle after kicks [deg] | "
              "Settling time [s] | Control effort [N²s] | Peak force [N] |\n|---|---|---|---|---|---|---|---|")


def style(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.xaxis.label.set_color(INK2)
    ax.yaxis.label.set_color(INK2)
    ax.title.set_color(INK)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traces", default="results/traces")
    ap.add_argument("--out", default="results")
    ap.add_argument("--predictor", default=None, help="trace_<name>.csv to use (default: user, else recursive)")
    ap.add_argument("--stress", type=float, default=3.0, help="delay scale of the stress scenario")
    args = ap.parse_args()

    def trace(name):
        return os.path.join(args.traces, f"trace_{name}.csv")

    pred = args.predictor or ("user" if os.path.exists(trace("user")) else "recursive")
    main_trace = trace(pred)
    delays = pd.read_csv(main_trace)
    actual, predicted = delays.iloc[:, 1].to_numpy(), delays.iloc[:, 2].to_numpy()
    mean_delay = actual.mean()
    os.makedirs(os.path.join(args.out, "states"), exist_ok=True)

    rows = []  # everything also goes to summary.csv
    md = ["# Delay-compensation study: results", ""]
    md += [f"Trace: `{os.path.basename(main_trace)}`, {len(actual)} packets at 20 ms = {len(actual) * 0.02:.0f} s. "
           f"Actual delay {actual.min():.1f} to {actual.max():.1f} ms (mean {mean_delay:.1f} ms); "
           f"prediction error MAE {np.abs(predicted - actual).mean():.2f} ms, max {np.abs(predicted - actual).max():.2f} ms.",
           "",
           f"Scenario: initial pole angle {np.degrees(ANGLE0):.1f} deg, the pole counts as fallen above "
           f"{np.degrees(FALL):.1f} deg ({FALL} rad), {KICK:g} N / 50 ms force pulses on the cart every 5 s from t = 10 s. "
           "Settling time: last time the pole angle is outside +/-1 deg before the first pulse. "
           "Control effort: integral of u² over the run.", ""]

    # ---- 1) Main comparison at the measured delays and at the stress scale -------------------------
    state_files = {}
    for scale, title in ((1.0, "Measured delays (scale 1)"), (args.stress, f"Stress test (delays x {args.stress:g})")):
        md += [f"## {title}: loop delay {actual.min() * scale:.0f} to {actual.max() * scale:.0f} ms", "", TABLE_HEAD]
        for c in CONTROLLERS:
            states = os.path.join(args.out, "states", f"{c}_x{scale:g}.csv")
            r = run(main_trace, c, scale, states=states)
            state_files[(c, scale)] = states
            rows.append(dict(scenario=f"scale_{scale:g}", predictor=pred, noise=0.0, **r))
            md.append(fmt_row(LABEL[c], r))
        md.append("")

    # ---- 2) Noisy samples ---------------------------------------------------------------------------
    md += [f"## Noisy samples (angle noise {NOISE} rad, velocities 10 to 20 times noisier)", "", TABLE_HEAD]
    for scale in (1.0, args.stress):
        for c in CONTROLLERS:
            r = run(main_trace, c, scale, noise=NOISE)
            rows.append(dict(scenario=f"noise_scale_{scale:g}", predictor=pred, noise=NOISE, **r))
            md.append(fmt_row(f"x{scale:g}: {LABEL[c]}", r))
    md.append("")

    # ---- 3) Stability map: how much delay does each controller tolerate? ----------------------------
    scales = [1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9, 10, 11]
    sweep = {c: [run(main_trace, c, s) for s in scales] for c in CONTROLLERS[:3]}
    md += ["## Delay tolerance (same trace, delays scaled)", "",
           "Entries: max pole angle after the kicks start [deg], or the time of the fall.", "",
           "| Delay scale | Mean loop delay [ms] | " + " | ".join(LABEL[c] for c in sweep) + " |",
           "|---|---|" + "---|" * len(sweep)]
    for i, s in enumerate(scales):
        cells = []
        for c in sweep:
            r = sweep[c][i]
            rows.append(dict(scenario=f"sweep_{s:g}", predictor=pred, noise=0.0, **r))
            cells.append(f"fell at {r['survival_time_s']:.2f} s" if r["fallen"] else f"{r['max_phi_after_settle_deg']:.2f}")
        md.append(f"| {s:g} | {mean_delay * s:.0f} | " + " | ".join(cells) + " |")
    md.append("")

    # ---- 4) How good does the delay prediction have to be? ------------------------------------------
    names = [n for n in ("user", "recursive", "persistence", "constant", "oracle") if os.path.exists(trace(n))]
    md += ["## Sensitivity to the delay prediction (T1: state predictor + LQR)", "",
           "Entries: max pole angle after the kicks start [deg], or the time of the fall. "
           "`oracle` uses the actual delay and is a reference only (it violates the no-leakage rule).", "",
           "| Predictor | MAE [ms] | " + " | ".join(f"x{s:g}" for s in (1, 3, 6, 8)) + " |", "|---|---|---|---|---|---|"]
    for n in names:
        d = pd.read_csv(trace(n))
        mae = np.abs(d.iloc[:, 2] - d.iloc[:, 1]).mean()
        cells = []
        for s in (1, 3, 6, 8):
            r = run(trace(n), "predictor", s)
            rows.append(dict(scenario=f"predictor_quality_{s:g}", predictor=n, noise=0.0, **r))
            cells.append(f"fell at {r['survival_time_s']:.2f} s" if r["fallen"] else f"{r['max_phi_after_settle_deg']:.2f}")
        md.append(f"| {n} | {mae:.2f} | " + " | ".join(cells) + " |")
    md.append("")

    pd.DataFrame(rows).to_csv(os.path.join(args.out, "summary.csv"), index=False)
    with open(os.path.join(args.out, "summary.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    print("\n".join(md))

    # ---- Plots ---------------------------------------------------------------------------------------
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})

    # Figure 1: delay trace
    fig, ax = plt.subplots(figsize=(9, 3.4))
    n = 400
    ax.plot(np.arange(n), actual[:n], color=COLOR["none"], linewidth=2, label="Actual (injected into the plant)")
    ax.plot(np.arange(n), predicted[:n], color=COLOR["predictor"], linewidth=2, label="Predicted (seen by the controller)")
    ax.set_xlabel("Packet (one every 20 ms)")
    ax.set_ylabel("Loop delay [ms]")
    ax.set_title(f"Delay trace, first {n} packets (predictor: {pred})", loc="left", fontsize=11)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, labelcolor=INK2)
    style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig1_delay_trace.png"), dpi=150)
    plt.close(fig)

    # Figure 2: pole angle over time, baseline vs. compensated, measured and stress delays
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.4), gridspec_kw={"width_ratios": [1, 2]})
    fall_deg = np.degrees(FALL)
    for row, scale in enumerate((1.0, args.stress)):
        for col, (t0, t1) in enumerate(((0, 2.0), (0, len(actual) * 0.02))):
            ax = axes[row][col]
            for sign in (1, -1):
                ax.axhline(sign * fall_deg, color=INK2, linewidth=1, linestyle=(0, (4, 3)))
            for c in ("none", "predictor", "augmented"):
                s = pd.read_csv(state_files[(c, scale)])
                s = s[(s.t >= t0) & (s.t <= t1)]
                ax.plot(s.t, np.degrees(s.phi), color=COLOR[c], linewidth=2 if col == 0 else 1.3, label=LABEL[c])
                if c == "none" and len(s) and abs(s.phi.iloc[-1]) > FALL * 0.99 and col == 0:
                    ax.annotate("falls", (s.t.iloc[-1], np.degrees(s.phi.iloc[-1])), textcoords="offset points",
                                xytext=(8, -3), color=INK, fontsize=9)
            ax.set_xlim(t0, t1)
            ax.set_ylim(-14, 14)
            lo, hi = actual.min() * scale, actual.max() * scale
            ax.set_title((f"Delay {lo:.0f} to {hi:.0f} ms" + (" (measured)" if scale == 1 else f" (x {scale:g})")
                          + (": first 2 s" if col == 0 else ": full run with 2 N kicks")), loc="left", fontsize=10.5)
            if col == 0:
                ax.set_ylabel("Pole angle [deg]")
                ax.text(t1, fall_deg + 0.4, "fall threshold", ha="right", va="bottom", color=INK2, fontsize=8.5)
            if row == 1:
                ax.set_xlabel("Time [s]")
            style(ax)
    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="lower center", ncol=3, labelcolor=INK2)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(os.path.join(args.out, "fig2_pole_angle.png"), dpi=150)
    plt.close(fig)

    # Figure 3: delay tolerance
    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    x = mean_delay * np.array(scales)
    for c in sweep:
        y = [fall_deg if r["fallen"] else r["max_phi_after_settle_deg"] for r in sweep[c]]
        ok = np.array([not r["fallen"] for r in sweep[c]])
        ax.plot(x[ok], np.array(y)[ok], color=COLOR[c], linewidth=2, marker="o", markersize=6,
                markeredgecolor="white", markeredgewidth=1.5, label=LABEL[c])
        if (~ok).any():
            ax.plot(x[~ok], np.array(y)[~ok], linestyle="none", marker="X", markersize=9, color=COLOR[c],
                    markeredgecolor="white", markeredgewidth=1.2)
    ax.axhline(fall_deg, color=INK2, linewidth=1, linestyle=(0, (4, 3)))
    ax.text(x[0], fall_deg + 0.25, "fall threshold (X = pole fell)", color=INK2, fontsize=8.5, va="bottom")
    ax.axvspan(actual.min(), actual.max(), color="#efefef", zorder=0)
    ax.text(actual.max() + 2, 8.0, "measured\n5G delays", color=INK2, fontsize=8.5, va="bottom")
    ax.set_ylim(0, fall_deg + 1.5)
    ax.set_xlabel("Mean loop delay [ms] (measured trace, scaled)")
    ax.set_ylabel("Max pole angle after kicks [deg]")
    ax.set_title("Delay tolerance of each controller", loc="left", fontsize=11)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, labelcolor=INK2)
    style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig3_delay_tolerance.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
