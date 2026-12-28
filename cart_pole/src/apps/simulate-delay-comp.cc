/**
 * SPDX-License-Identifier: MIT
 *
 * Networked inverted pendulum with measured network delays and delay-compensating controllers.
 *
 * The plant samples its state every Ts and sends it to the remote controller. The control value
 * computed for sample k takes effect at the plant at
 *
 *         t_k + actualDelay_k            (actualDelay from the trace file)
 *
 * while the controller only knows predictedDelay_k (second delay column of the trace file).
 * This is the same lumped loop-delay model as in simulate-event_queue (sendTime -> rcvdTime).
 *
 * Input trace (CSV with header):   Step,Actual (ms),Predicted (ms)
 * Output trace (CSV with header):  t,x,v,phi,omega,u
 * A one-line JSON summary of the run is printed to stdout.
 */

#include "../controller/delay_compensation.h"
#include "../inverted_pendulum/inverted_pendulum.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

// Plant parameters: identical to simulate-event_queue.cc
#define PARAM_m 0.2
#define PARAM_M 0.5
#define PARAM_I 0.006
#define PARAM_l 0.3

// Duration of a plant simulation step [s] (identical to simulate-event_queue.cc)
#define PARAM_DT 0.0001

// LQR gain matrix of the repository (Q = diag(0.01, 0, 10, 0), R = 0.01, see scripts/lqr_gains.mat)
#define LQR_K_ANGLE                                                                                                    \
        {                                                                                                              \
                -1.0000000000001679, -2.7126628569811633, 42.94618303488281, 5.411763498735041                         \
        }

struct Options {
        std::string input;
        std::string output;
        std::string controller = "none";
        double Ts = 0.02;             // sampling period [s]
        double delayScale = 1.0;      // multiplies actual and predicted delays (stress test)
        double angle0 = 0.1;          // initial pole angle [rad]
        double fallAngle = 0.2;       // the pole counts as fallen if |phi| exceeds this [rad]
        double distForce = 0.0;       // amplitude of the disturbance pulses on the cart [N]
        double distStart = 10.0;      // time of the first disturbance pulse [s]
        double distPeriod = 5.0;      // period of the disturbance pulses [s]
        double distWidth = 0.05;      // width of a disturbance pulse [s]
        double noisePhi = 0.0;        // std. dev. of the angle measurement noise [rad]
        double uMax = 0.0;            // actuator limit [N], 0 = unlimited (as in the repository)
        double settleBand = M_PI / 180.0; // settling band of the pole angle [rad]
        int decimation = 10;          // write every n-th plant step to the output trace
        unsigned seed = 1;
        double printGainDelay = -1.0; // diagnostics: print the augmented LQR gain for this delay [s] and exit
};

static void usage(const char *progname)
{
        fprintf(stderr,
                "Usage: %s -i <delays.csv> [-o <states.csv>] [options]\n"
                "  -i <file>   delay trace: Step,Actual (ms),Predicted (ms)\n"
                "  -o <file>   output state trace: t,x,v,phi,omega,u\n"
                "  -c <name>   controller: none | predictor | augmented | kalman   (default none)\n"
                "  -T <s>      sampling period (default 0.02)\n"
                "  -s <f>      scale factor for actual and predicted delays (default 1)\n"
                "  -a <rad>    initial pole angle (default 0.1)\n"
                "  -f <rad>    fall threshold for |phi| (default 0.2)\n"
                "  -w <N>      amplitude of disturbance pulses on the cart, alternating sign (default 0 = off)\n"
                "  -n <rad>    std. dev. of angle measurement noise (default 0); the other states scale with it\n"
                "  -u <N>      actuator limit (default 0 = unlimited)\n"
                "  -D <n>      output decimation (default 10)\n"
                "  -r <seed>   seed of the measurement noise (default 1)\n"
                "  -G <ms>     diagnostics: print the delay-augmented LQR gain for this delay and exit\n",
                progname);
}

static int parse_cmdline_args(int argc, char *argv[], Options &o)
{
        int opt;
        while ((opt = getopt(argc, argv, "i:o:c:T:s:a:f:w:n:u:D:r:G:")) != -1) {
                switch (opt) {
                case 'i':
                        o.input = optarg;
                        break;
                case 'o':
                        o.output = optarg;
                        break;
                case 'c':
                        o.controller = optarg;
                        break;
                case 'T':
                        o.Ts = atof(optarg);
                        break;
                case 's':
                        o.delayScale = atof(optarg);
                        break;
                case 'a':
                        o.angle0 = atof(optarg);
                        break;
                case 'f':
                        o.fallAngle = atof(optarg);
                        break;
                case 'w':
                        o.distForce = atof(optarg);
                        break;
                case 'n':
                        o.noisePhi = atof(optarg);
                        break;
                case 'u':
                        o.uMax = atof(optarg);
                        break;
                case 'D':
                        o.decimation = atoi(optarg);
                        break;
                case 'r':
                        o.seed = (unsigned)atoi(optarg);
                        break;
                case 'G':
                        o.printGainDelay = atof(optarg) * 1e-3;
                        break;
                default:
                        return -1;
                }
        }
        if (o.printGainDelay >= 0.0)
                return 0;
        if (o.input.empty() || o.Ts <= 0.0 || o.decimation < 1)
                return -1;
        return 0;
}

struct DelayTrace {
        std::vector<double> actual;    // [s]
        std::vector<double> predicted; // [s]
};

static DelayTrace read_delay_trace(const std::string &path, double scale)
{
        std::ifstream in(path);
        if (!in.is_open()) {
                perror("Could not open delay trace");
                exit(1);
        }
        DelayTrace trace;
        std::string line;
        std::getline(in, line); // header
        while (std::getline(in, line)) {
                std::stringstream ss(line);
                std::string step, actual, predicted;
                std::getline(ss, step, ',');
                std::getline(ss, actual, ',');
                std::getline(ss, predicted, ',');
                if (actual.empty() || predicted.empty())
                        continue;
                trace.actual.push_back(std::stod(actual) * 1e-3 * scale);
                trace.predicted.push_back(std::stod(predicted) * 1e-3 * scale);
        }
        if (trace.actual.empty()) {
                fprintf(stderr, "Delay trace %s contains no samples.\n", path.c_str());
                exit(1);
        }
        return trace;
}

struct PendingControl {
        long applyStep;
        unsigned long seq;
        double u;

        bool operator<(const PendingControl &other) const
        {
                return applyStep > other.applyStep; // earliest first
        }
};

int main(int argc, char *argv[])
{
        Options opt;
        if (parse_cmdline_args(argc, argv, opt) == -1) {
                usage(argv[0]);
                return 1;
        }

        if (opt.printGainDelay >= 0.0) {
                const PendulumParams p = {PARAM_m, PARAM_M, PARAM_I, PARAM_l};
                Mat Q(4, 4), R(1, 1);
                Q(0, 0) = 0.01;
                Q(2, 2) = 10.0;
                R(0, 0) = 0.01;
                AugmentedLQR lqr(p, opt.Ts, opt.printGainDelay, Q, R);
                const Mat &gain = lqr.gain(opt.printGainDelay);
                for (int i = 0; i < gain.c; i++)
                        printf("%.10g%s", gain(0, i), i + 1 < gain.c ? "," : "\n");
                return 0;
        }

        const DelayTrace trace = read_delay_trace(opt.input, opt.delayScale);
        const PendulumParams params = {PARAM_m, PARAM_M, PARAM_I, PARAM_l};
        const pendulum_state_t K = LQR_K_ANGLE;

        // Measurement noise: positions come from encoders, velocities from differentiation (noisier).
        const double noiseStd[4] = {0.5 * opt.noisePhi, 10.0 * opt.noisePhi, opt.noisePhi, 20.0 * opt.noisePhi};

        std::unique_ptr<DelayController> ctrl;
        if (opt.controller == "none") {
                ctrl.reset(new UncompensatedLQR(K));
        } else if (opt.controller == "predictor") {
                ctrl.reset(new PredictorLQR(params, K));
        } else if (opt.controller == "augmented") {
                double maxPredicted = 0.0;
                for (double d : trace.predicted)
                        maxPredicted = std::max(maxPredicted, d);
                Mat Q(4, 4), R(1, 1);
                Q(0, 0) = 0.01;
                Q(2, 2) = 10.0;
                R(0, 0) = 0.01;
                ctrl.reset(new AugmentedLQR(params, opt.Ts, maxPredicted, Q, R));
        } else if (opt.controller == "kalman") {
                // Process noise per sampling period: unknown cart forces act on the two velocities.
                Mat W(4, 4), V(4, 4);
                W(0, 0) = 1e-10;
                W(1, 1) = 1e-4;
                W(2, 2) = 1e-10;
                W(3, 3) = 1e-3;
                for (int i = 0; i < 4; i++)
                        V(i, i) = std::max(noiseStd[i] * noiseStd[i], 1e-12);
                ctrl.reset(new KalmanPredictorLQR(params, K, opt.Ts, W, V));
        } else {
                usage(argv[0]);
                return 1;
        }

        pendulum_state_t stateInitial = {0.0, 0.0, opt.angle0, 0.0};
        InvertedPendulum pendulum(PARAM_m, PARAM_M, PARAM_I, PARAM_l, 0.0, stateInitial);

        const long stepsPerSample = std::lround(opt.Ts / PARAM_DT);
        const long totalSteps = (long)trace.actual.size() * stepsPerSample;

        std::priority_queue<PendingControl> inFlight;
        unsigned long appliedSeq = 0;
        double uApplied = 0.0;

        std::mt19937 rng(opt.seed);
        std::normal_distribution<double> gauss(0.0, 1.0);

        std::ofstream out;
        if (!opt.output.empty()) {
                out.open(opt.output);
                if (!out.is_open()) {
                        perror("Could not open output file");
                        return 1;
                }
                out << "t,x,v,phi,omega,u" << std::endl;
        }

        // Metrics
        bool fallen = false;
        double survivalTime = 0.0;
        double maxPhi = std::fabs(opt.angle0), maxPhiAfterSettle = 0.0, maxX = 0.0, maxU = 0.0;
        double effort = 0.0, phiSq = 0.0;
        double lastOutsideBand = 0.0;
        const double settleWindow = opt.distForce != 0.0 ? opt.distStart : 1e300;

        state_sequence_t scratch;
        long step = 0;
        for (; step < totalSteps; step++) {
                const double t = step * PARAM_DT;

                // Plant samples its state; the controller computes the control value for this sample.
                if (step % stepsPerSample == 0) {
                        const unsigned long k = step / stepsPerSample;
                        pendulum_state_t sample = pendulum.get_state();
                        for (int i = 0; i < 4; i++)
                                if (noiseStd[i] > 0.0)
                                        sample[i] += noiseStd[i] * gauss(rng);

                        // The controller sees the PREDICTED delay only ...
                        double u = ctrl->control(k, t, sample, trace.predicted[k]);
                        if (opt.uMax > 0.0)
                                u = std::max(-opt.uMax, std::min(opt.uMax, u));

                        // ... while the network applies the ACTUAL delay.
                        const long delaySteps = (long)std::ceil(trace.actual[k] / PARAM_DT - 1e-9);
                        inFlight.push({step + std::max(0L, delaySteps), k, u});
                }

                // Control values arriving at the plant; out-of-order (older) packets are dropped.
                while (!inFlight.empty() && inFlight.top().applyStep <= step) {
                        const PendingControl pc = inFlight.top();
                        inFlight.pop();
                        if (pc.seq >= appliedSeq) {
                                appliedSeq = pc.seq;
                                uApplied = pc.u;
                        }
                }

                // Disturbance: short force pulses on the cart with alternating sign.
                double disturbance = 0.0;
                if (opt.distForce != 0.0 && t >= opt.distStart) {
                        const double rel = t - opt.distStart;
                        const long pulse = (long)std::floor(rel / opt.distPeriod);
                        if (rel - pulse * opt.distPeriod < opt.distWidth)
                                disturbance = (pulse % 2 == 0 ? 1.0 : -1.0) * opt.distForce;
                }

                pendulum.set_force(uApplied + disturbance);
                scratch.clear();
                pendulum.simulate(PARAM_DT, scratch);

                const pendulum_state_t &s = pendulum.get_state();
                const double tNext = (step + 1) * PARAM_DT;
                const double absPhi = std::fabs(s[2]);

                maxPhi = std::max(maxPhi, absPhi);
                maxX = std::max(maxX, std::fabs(s[0]));
                maxU = std::max(maxU, std::fabs(uApplied));
                effort += uApplied * uApplied * PARAM_DT;
                phiSq += s[2] * s[2] * PARAM_DT;
                if (tNext < settleWindow && absPhi > opt.settleBand)
                        lastOutsideBand = tNext;
                if (tNext >= settleWindow)
                        maxPhiAfterSettle = std::max(maxPhiAfterSettle, absPhi);

                if (out.is_open() && (step + 1) % opt.decimation == 0)
                        out << tNext << "," << s[0] << "," << s[1] << "," << s[2] << "," << s[3] << "," << uApplied
                            << "\n";

                survivalTime = tNext;
                if (absPhi > opt.fallAngle || !std::isfinite(s[2])) {
                        fallen = true;
                        step++;
                        break;
                }
        }

        const double duration = totalSteps * PARAM_DT;
        const double simTime = step * PARAM_DT;
        printf("{\"controller\": \"%s\", \"delay_scale\": %g, \"duration_s\": %.4f, \"fallen\": %s, "
               "\"survival_time_s\": %.4f, \"max_phi_deg\": %.4f, \"max_phi_after_settle_deg\": %.4f, "
               "\"rms_phi_deg\": %.5f, \"settling_time_s\": %s, \"control_effort_N2s\": %.5f, "
               "\"peak_force_N\": %.4f, \"max_x_m\": %.4f}\n",
               opt.controller.c_str(), opt.delayScale, duration, fallen ? "true" : "false", survivalTime,
               maxPhi * 180.0 / M_PI, maxPhiAfterSettle * 180.0 / M_PI,
               std::sqrt(phiSq / std::max(simTime, PARAM_DT)) * 180.0 / M_PI,
               (fallen && survivalTime < settleWindow) ? "null" : std::to_string(lastOutsideBand).c_str(), effort, maxU, maxX);

        return 0;
}
