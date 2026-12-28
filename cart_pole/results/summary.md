# Delay-compensation study: results

Trace: `trace_user.csv`, 3500 packets at 20 ms = 70 s. Actual delay 16.2 to 21.9 ms (mean 18.7 ms); prediction error MAE 0.20 ms, max 3.83 ms.

Scenario: initial pole angle 5.7 deg, the pole counts as fallen above 11.5 deg (0.2 rad), 2 N / 50 ms force pulses on the cart every 5 s from t = 10 s. Settling time: last time the pole angle is outside +/-1 deg before the first pulse. Control effort: integral of u² over the run.

## Measured delays (scale 1): loop delay 16 to 22 ms

| Controller | Result | Survival time [s] | Max pole angle [deg] | Max angle after kicks [deg] | Settling time [s] | Control effort [N²s] | Peak force [N] |
|---|---|---|---|---|---|---|---|
| Uncompensated LQR (baseline) | upright | 70.00 / 70 | 5.78 | 1.39 | 0.15 | 5.0 | 4.6 |
| T1: state predictor + LQR | upright | 70.00 / 70 | 5.78 | 1.40 | 0.19 | 3.4 | 4.7 |
| T2: delay-augmented LQR | upright | 70.00 / 70 | 5.78 | 1.49 | 0.20 | 3.0 | 4.0 |
| T3: Kalman filter + predictor + LQR | upright | 70.00 / 70 | 5.78 | 1.40 | 0.19 | 3.4 | 4.7 |

## Stress test (delays x 3): loop delay 49 to 66 ms

| Controller | Result | Survival time [s] | Max pole angle [deg] | Max angle after kicks [deg] | Settling time [s] | Control effort [N²s] | Peak force [N] |
|---|---|---|---|---|---|---|---|
| Uncompensated LQR (baseline) | fell | 0.44 / 70 | 11.46 | 0.00 | - | 17.8 | 15.5 |
| T1: state predictor + LQR | upright | 70.00 / 70 | 6.14 | 2.40 | 0.48 | 5.5 | 5.6 |
| T2: delay-augmented LQR | upright | 70.00 / 70 | 6.15 | 2.48 | 0.58 | 4.9 | 4.8 |
| T3: Kalman filter + predictor + LQR | upright | 70.00 / 70 | 6.14 | 2.40 | 0.48 | 5.5 | 5.6 |

## Noisy samples (angle noise 0.002 rad, velocities 10 to 20 times noisier)

| Controller | Result | Survival time [s] | Max pole angle [deg] | Max angle after kicks [deg] | Settling time [s] | Control effort [N²s] | Peak force [N] |
|---|---|---|---|---|---|---|---|
| x1: Uncompensated LQR (baseline) | upright | 70.00 / 70 | 5.78 | 1.52 | 0.15 | 10.8 | 4.6 |
| x1: T1: state predictor + LQR | upright | 70.00 / 70 | 5.78 | 1.52 | 0.19 | 10.0 | 4.6 |
| x1: T2: delay-augmented LQR | upright | 70.00 / 70 | 5.78 | 1.60 | 0.21 | 8.0 | 4.0 |
| x1: T3: Kalman filter + predictor + LQR | upright | 70.00 / 70 | 5.78 | 1.79 | 0.19 | 5.4 | 4.6 |
| x3: Uncompensated LQR (baseline) | fell | 0.46 / 70 | 11.46 | 0.00 | - | 19.2 | 14.5 |
| x3: T1: state predictor + LQR | upright | 70.00 / 70 | 6.14 | 2.47 | 0.56 | 16.3 | 5.5 |
| x3: T2: delay-augmented LQR | upright | 70.00 / 70 | 6.15 | 2.56 | 0.59 | 12.9 | 4.7 |
| x3: T3: Kalman filter + predictor + LQR | upright | 70.00 / 70 | 6.14 | 2.77 | 0.57 | 8.7 | 5.5 |

## Delay tolerance (same trace, delays scaled)

Entries: max pole angle after the kicks start [deg], or the time of the fall.

| Delay scale | Mean loop delay [ms] | Uncompensated LQR (baseline) | T1: state predictor + LQR | T2: delay-augmented LQR |
|---|---|---|---|---|
| 1 | 19 | 1.39 | 1.40 | 1.49 |
| 1.5 | 28 | 1.68 | 1.63 | 1.72 |
| 2 | 37 | 1.98 | 1.88 | 1.96 |
| 2.5 | 47 | fell at 3.63 s | 2.13 | 2.22 |
| 3 | 56 | fell at 0.44 s | 2.40 | 2.48 |
| 4 | 75 | fell at 0.29 s | 2.96 | 3.05 |
| 5 | 93 | fell at 0.30 s | 3.58 | 3.67 |
| 6 | 112 | fell at 0.32 s | 4.24 | 4.34 |
| 7 | 131 | fell at 0.35 s | 4.97 | 5.07 |
| 8 | 150 | fell at 0.38 s | 5.77 | 5.88 |
| 9 | 168 | fell at 0.41 s | 6.65 | 6.78 |
| 10 | 187 | fell at 0.44 s | 7.63 | 7.78 |
| 11 | 206 | fell at 0.24 s | fell at 0.24 s | fell at 0.24 s |

## Sensitivity to the delay prediction (T1: state predictor + LQR)

Entries: max pole angle after the kicks start [deg], or the time of the fall. `oracle` uses the actual delay and is a reference only (it violates the no-leakage rule).

| Predictor | MAE [ms] | x1 | x3 | x6 | x8 |
|---|---|---|---|---|---|
| user | 0.20 | 1.40 | 2.40 | 4.24 | 5.77 |
| recursive | 1.20 | 1.40 | 2.48 | 4.41 | 10.25 |
| persistence | 0.13 | 1.40 | 2.40 | 4.24 | 5.77 |
| constant | 1.27 | 1.40 | 2.43 | 4.31 | 9.07 |
| oracle | 0.00 | 1.40 | 2.40 | 4.24 | 5.76 |

