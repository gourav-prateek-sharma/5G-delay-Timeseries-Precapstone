/**
 * SPDX-License-Identifier: MIT
 *
 * Delay-compensating controllers for the networked inverted pendulum.
 *
 * All controllers in this file obey the same information constraint: they see
 *   - the plant state sampled at the (known) send time t_k of packet k,
 *   - the control values they sent themselves (u_0 ... u_{k-1}),
 *   - a *predicted* loop delay d^_k for every packet (e.g., from an LSTM).
 * They never see the delay that the network actually applies.
 *
 * Three techniques are implemented:
 *
 *   1. PredictorLQR      Model-based state predictor (Smith-predictor / "predictor
 *                        feedback"): the sampled state is integrated forward with the
 *                        non-linear cart-pole equations over the predicted delay, using
 *                        the buffered past control values, and the LQR gain is applied
 *                        to the predicted state.
 *   2. AugmentedLQR      Delay-augmented discrete LQR: the sampled-data model is
 *                        augmented with the control values that are still "in flight"
 *                        and a discrete Riccati equation is solved for the augmented
 *                        system. The gain is scheduled on the predicted delay.
 *   3. KalmanPredictorLQR  Steady-state Kalman filter (for noisy samples) followed by
 *                        the state predictor of technique 1.
 */

#ifndef DELAY_COMPENSATION_H
#define DELAY_COMPENSATION_H

#include "../inverted_pendulum/inverted_pendulum.h"

#include <deque>
#include <map>
#include <vector>

/* ------------------------------------------------------------------------- */
/* Minimal dense matrix helpers (the repository has no linear algebra library) */
/* ------------------------------------------------------------------------- */

struct Mat {
        int r, c;
        std::vector<double> a;

        Mat() : r(0), c(0) {}
        Mat(int r, int c) : r(r), c(c), a(r * c, 0.0) {}

        double &operator()(int i, int j) { return a[i * c + j]; }
        double operator()(int i, int j) const { return a[i * c + j]; }

        static Mat eye(int n);
};

Mat operator*(const Mat &x, const Mat &y);
Mat operator+(const Mat &x, const Mat &y);
Mat operator-(const Mat &x, const Mat &y);
Mat operator*(double s, const Mat &x);
Mat transpose(const Mat &x);
/** Solve A X = B by Gaussian elimination with partial pivoting. */
Mat solve(Mat A, Mat B);
/** Matrix exponential (scaling and squaring with a Taylor series). */
Mat expm(const Mat &A);
/**
 * Zero-order-hold discretisation over the interval T:
 * Phi = e^(A T), Gamma = int_0^T e^(A s) ds B.
 */
void c2d(const Mat &A, const Mat &B, double T, Mat &Phi, Mat &Gamma);
/**
 * Discrete algebraic Riccati equation solved by fixed-point iteration.
 *
 * @param P in: start value (warm start; pass Q for a cold start), out: solution
 * @return gain K = (R + B'PB)^-1 B'PA
 */
Mat dare(const Mat &A, const Mat &B, const Mat &Q, const Mat &R, Mat &P, double tol = 1e-10, int maxIter = 200000);

/* ------------------------------------------------------------------------- */
/* Plant model as known to the controller                                     */
/* ------------------------------------------------------------------------- */

struct PendulumParams {
        double m; // mass of pendulum [kg]
        double M; // mass of cart [kg]
        double I; // moment of inertia [kg*m^2]
        double l; // length to centre of mass [m]
};

/** Linearisation of InvertedPendulum::operator() around the upright position. */
void linearise(const PendulumParams &p, Mat &A, Mat &B);

/**
 * The controller's memory of what it has sent, and when it *believes* each
 * control value starts to act on the cart (send time + predicted delay).
 *
 * The plant applies a received control value only if its sequence number is
 * not older than the one currently applied; the same rule is mirrored here.
 */
class ControlHistory
{
      public:
        void add(unsigned long seq, double believedApplyTime, double u);

        /** Force that the controller believes is acting on the cart at time t. */
        double force_at(double t) const;

        /** Believed switching times in the open interval (t0, t1), sorted. */
        std::vector<double> breakpoints(double t0, double t1) const;

        /** Control value of packet (latest - i), 0.0 if not available. i = 0 is the latest. */
        double past(unsigned i) const;

      private:
        struct Entry {
                unsigned long seq;
                double time;
                double u;
        };
        std::deque<Entry> entries;
        static const size_t maxEntries = 512;
};

/**
 * Integrate the non-linear cart-pole model from t0 to t1 with the forces from
 * the control history (piece-wise constant, no disturbance).
 * Uses the repository's InvertedPendulum class, i.e., exactly the same
 * equations of motion as the plant simulation.
 */
pendulum_state_t propagate(const PendulumParams &p, const ControlHistory &hist, pendulum_state_t x, double t0,
                           double t1, double maxStep = 0.001);

/* ------------------------------------------------------------------------- */
/* Controllers                                                                */
/* ------------------------------------------------------------------------- */

class DelayController
{
      public:
        virtual ~DelayController() = default;

        /**
         * Compute the control value for packet seq.
         *
         * @param seq sequence number of the packet
         * @param tSample time at which the state was sampled (send time) [s]
         * @param sample sampled state (possibly noisy)
         * @param predictedDelay predicted loop delay of this packet [s]
         * @return force u [N]
         */
        virtual double control(unsigned long seq, double tSample, const pendulum_state_t &sample,
                               double predictedDelay) = 0;
};

/** Baseline: plain state feedback on the (stale) sample, no compensation. */
class UncompensatedLQR : public DelayController
{
      public:
        UncompensatedLQR(const pendulum_state_t &K);
        double control(unsigned long seq, double tSample, const pendulum_state_t &sample,
                       double predictedDelay) override;

      private:
        const pendulum_state_t K;
};

/** Technique 1: model-based state predictor + LQR. */
class PredictorLQR : public DelayController
{
      public:
        PredictorLQR(const PendulumParams &p, const pendulum_state_t &K);
        double control(unsigned long seq, double tSample, const pendulum_state_t &sample,
                       double predictedDelay) override;

      protected:
        const PendulumParams p;
        const pendulum_state_t K;
        ControlHistory hist;
};

/** Technique 2: delay-augmented discrete LQR, gain scheduled on the predicted delay. */
class AugmentedLQR : public DelayController
{
      public:
        /**
         * @param Ts sampling period [s]
         * @param maxDelay upper bound of the predicted delay [s] (defines the number of buffered inputs)
         * @param Q state weight (4x4), R input weight (1x1), as for the continuous LQR
         * @param delayGrid resolution of the gain schedule [s]
         */
        AugmentedLQR(const PendulumParams &p, double Ts, double maxDelay, const Mat &Q, const Mat &R,
                     double delayGrid = 0.00025);
        double control(unsigned long seq, double tSample, const pendulum_state_t &sample,
                       double predictedDelay) override;

        /** Gain for a given delay (exposed for verification). */
        const Mat &gain(double delay);

      private:
        Mat A, B, Q, R;
        const double Ts;
        const double delayGrid;
        int L; // number of buffered past inputs
        std::map<long, Mat> gains;
        Mat Pwarm;
        ControlHistory hist;
};

/** Technique 3: steady-state Kalman filter on noisy samples + state predictor + LQR. */
class KalmanPredictorLQR : public PredictorLQR
{
      public:
        /**
         * @param W process noise covariance per sampling period (4x4)
         * @param V measurement noise covariance (4x4)
         */
        KalmanPredictorLQR(const PendulumParams &p, const pendulum_state_t &K, double Ts, const Mat &W, const Mat &V);
        double control(unsigned long seq, double tSample, const pendulum_state_t &sample,
                       double predictedDelay) override;

      private:
        Mat Lf; // steady-state filter gain
        bool initialised;
        double tPrev;
        pendulum_state_t xHat;
};

#endif
