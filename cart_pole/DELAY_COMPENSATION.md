# Delay compensation with measured and predicted 5G delays

This extension injects a measured per-packet delay trace into the cart-pole simulation and compares
the repository's LQR with three delay-compensating controllers. The network applies the **actual**
delay; the controller only ever receives the **predicted** delay.

## What was added

| File | Purpose |
|---|---|
| `src/apps/simulate-delay-comp.cc` | Simulator app: same plant, parameters and 0.1 ms RK4 step as `simulate-event_queue`, delays from a CSV trace |
| `src/controller/delay_compensation.{h,cc}` | The controllers, plus small matrix helpers (matrix exponential, discrete Riccati solver) |
| `live/cartpole_live_simulation.html` | Live animation in the browser: both carts side by side, the delay trace replayed in an endless loop. Open the file by double-clicking it; nothing to install |
| `scripts/prepare_delay_trace.py` | Converts a delay series into `Step,Actual (ms),Predicted (ms)` traces |
| `run_delay_study.sh` | One command: build, prepare traces, run the study |
| `scripts/run_delay_study.py` | Runs all scenarios, writes `results/summary.md`, `summary.csv`, plots and state traces |
| `TE1.csv` | The measured IP-delay series (3500 packets, 16.2 to 21.9 ms) |

## How delays enter the simulation

The existing simulator is C++ (Boost odeint RK4, step `dt` = 0.1 ms). `simulate-event_queue` reads a
packet trace `pctNumber,rcvdTime,sendTime`: the plant samples its state at `sendTime`, the controller
computes the force from that sample, and the force takes effect at `rcvdTime`. The loop delay is
therefore lumped into `rcvdTime - sendTime`.

`simulate-delay-comp` uses the same model with a 20 ms sampling period (the cycle used by the
repository's 5G scenarios):

```
sample k taken at        t_k = k * 20 ms
controller computes u_k  from state(t_k), its own past u, and Predicted[k]
plant applies u_k at     t_k + Actual[k]        (older packets never overwrite newer ones)
```

No leakage by construction: `DelayController::control()` receives the sample, its timestamp and the
predicted delay. The actual delay is only used by the plant loop in `main()` to schedule when a force
arrives.

With the first packet dropped (the original app sends no control value for packet 0),
`simulate-delay-comp -c none` reproduces the pole angle of `simulate-event_queue -n 2` on the same
trace to within 2e-4 rad.

## Controllers

All use the repository's gain `LQR_K_ANGLE` or its weights (Q = diag(0.01, 0, 10, 0), R = 0.01).

* **Baseline (`-c none`)**: `u = -K x(t_k)`, the existing LQR acting on the stale sample.
* **T1, state predictor + LQR (`-c predictor`)**: keeps a buffer of sent control values with the time
  each is believed to take effect (`t_j + Predicted[j]`). The sample is integrated forward with the
  non-linear cart-pole equations (the repository's `InvertedPendulum` class) from `t_k` to
  `t_k + Predicted[k]`, and the LQR gain is applied to the predicted state.
* **T2, delay-augmented discrete LQR (`-c augmented`)**: the 20 ms sampled model is augmented with the
  control values still in flight, `z = [x; u(k-1); ...; u(k-L)]`, including the fractional part of the
  delay. A discrete Riccati equation is solved for the augmented system; the gain is scheduled on the
  predicted delay (0.25 ms grid). The C++ gains agree with SciPy's `solve_discrete_are` to 1e-7.
* **T3, Kalman filter + predictor + LQR (`-c kalman`)**: a steady-state Kalman filter cleans noisy
  samples before the T1 predictor. Without sensor noise it is identical to T1.

## Results

Scenario: initial pole angle 0.1 rad (5.7 deg), fall threshold 0.2 rad (11.5 deg), 2 N / 50 ms force
pulses on the cart every 5 s from t = 10 s, 70 s run (the whole trace). The repository's default
initial angle of 0.349 rad is already beyond the 0.2 rad threshold, so 0.1 rad is used instead.

The full tables are in [`results/summary.md`](results/summary.md).

**Measured delays (16 to 22 ms).** The uncompensated LQR does not fall: every controller keeps the
pole upright for the full 70 s, and the kicks deflect it by about 1.4 deg in all cases. Compensation
only lowers the control effort (from 5.0 to between 3.0 and 3.4 N²s).

**Where the baseline fails.** The uncompensated LQR is stable up to about 2.4 times the measured
delays and falls from 2.5 times (mean loop delay 47 ms). At 3 times (49 to 66 ms) it falls after
0.44 s; T1, T2 and T3 stay upright for 70 s with at most 2.6 deg after the kicks.

**Limits.** T1 holds up to 8 times the measured delays (mean 150 ms), T2 up to 10 times (187 ms).
From 11 times no controller can succeed with this initial angle: the pole passes 11.5 deg before the
first control value arrives.

**Prediction quality.** At the measured delays the prediction error (about 1 ms) has no visible
effect. It starts to matter above roughly 130 ms loop delay, where a constant or drifting prediction
nearly doubles the peak angle compared with an accurate one.

**Noise.** With noisy samples T3 roughly halves the control effort of T1 at the cost of a slightly
larger deflection (2.8 instead of 2.5 deg at 3 times the delays).

![Pole angle](results/fig2_pole_angle.png)
![Delay tolerance](results/fig3_delay_tolerance.png)

## Assumptions to check

* **Predicted delays** come from the hybrid LSTM (`models/lstm_hybrid.onnx`, run by
  `scripts/predict_lstm.py`; needs `pip install onnxruntime`). It predicts 10 steps recursively from 30
  measured delays. Scaling uses the min and max of `TE1.csv`, as in training. All delays before a block
  are assumed known when it starts.
* **Sampling period** 20 ms; the delay series has no timestamps.
* **Loop delay.** The IP delay is used as the complete loop delay (sample to actuation), as the
  repository's packet traces do. If it is a one-way delay that applies in both directions, the loop
  delay doubles (scale 2), where the baseline is still stable.
* **Delay scaling** in the stress test multiplies the actual and the predicted delays alike.

## How to run

Linux, macOS, or Windows with WSL (Ubuntu). Needs g++, the Boost headers and Python 3 with numpy,
pandas and matplotlib:

```
sudo apt update
sudo apt install -y g++ libboost-dev python3-pip
pip3 install numpy pandas matplotlib        # add --break-system-packages if pip asks for it
```

Then, in the repository root:

```
bash run_delay_study.sh              # uses TE1.csv
bash run_delay_study.sh other.csv    # any other delay file
```

The script compiles `simulate-delay-comp` directly with g++ (no CMake or SFML needed), prepares the
traces and runs the whole study. Results appear in `results/`: `summary.md` (tables), `summary.csv`,
`fig1_delay_trace.png`, `fig2_pole_angle.png`, `fig3_delay_tolerance.png` and `states/*.csv`.

The input file may be `SN,IP Delay (ms)` (stand-in predictions are generated) or
`Step,Actual (ms),Predicted (ms)` (your predictions are used).

Building with CMake also works (`cd src && mkdir build && cd build && cmake .. && make
simulate-delay-comp`), but the repository's CMake file additionally requires `libsfml-dev`.

Single run:

```
src/build/simulate-delay-comp -i results/traces/trace_recursive.csv -c predictor -s 3 -w 2 -o states.csv
```

`-c none|predictor|augmented|kalman`, `-s` delay scale, `-w` kick force, `-n` sensor noise, `-a`
initial angle, `-f` fall threshold. The output `t,x,v,phi,omega,u` can be played back with the
`visualization` app.
