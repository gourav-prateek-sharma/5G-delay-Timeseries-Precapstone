/**
 * SPDX-License-Identifier: MIT
 *
 * Delay-compensating controllers for the networked inverted pendulum.
 * See delay_compensation.h for an overview.
 */

#include "delay_compensation.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

// Gravity [m/s^2], same value as in inverted_pendulum.cc
static const double g = 9.8067;

/* ------------------------------------------------------------------------- */
/* Matrix helpers                                                             */
/* ------------------------------------------------------------------------- */

Mat Mat::eye(int n)
{
        Mat m(n, n);
        for (int i = 0; i < n; i++)
                m(i, i) = 1.0;
        return m;
}

Mat operator*(const Mat &x, const Mat &y)
{
        if (x.c != y.r)
                throw std::invalid_argument("matrix dimensions do not match");
        Mat z(x.r, y.c);
        for (int i = 0; i < x.r; i++)
                for (int k = 0; k < x.c; k++) {
                        const double xik = x(i, k);
                        if (xik == 0.0)
                                continue;
                        for (int j = 0; j < y.c; j++)
                                z(i, j) += xik * y(k, j);
                }
        return z;
}

Mat operator+(const Mat &x, const Mat &y)
{
        Mat z = x;
        for (size_t i = 0; i < z.a.size(); i++)
                z.a[i] += y.a[i];
        return z;
}

Mat operator-(const Mat &x, const Mat &y)
{
        Mat z = x;
        for (size_t i = 0; i < z.a.size(); i++)
                z.a[i] -= y.a[i];
        return z;
}

Mat operator*(double s, const Mat &x)
{
        Mat z = x;
        for (double &v : z.a)
                v *= s;
        return z;
}

Mat transpose(const Mat &x)
{
        Mat z(x.c, x.r);
        for (int i = 0; i < x.r; i++)
                for (int j = 0; j < x.c; j++)
                        z(j, i) = x(i, j);
        return z;
}

Mat solve(Mat A, Mat B)
{
        const int n = A.r;
        for (int col = 0; col < n; col++) {
                int piv = col;
                for (int i = col + 1; i < n; i++)
                        if (std::fabs(A(i, col)) > std::fabs(A(piv, col)))
                                piv = i;
                if (std::fabs(A(piv, col)) < 1e-300)
                        throw std::runtime_error("singular matrix");
                if (piv != col) {
                        for (int j = 0; j < n; j++)
                                std::swap(A(col, j), A(piv, j));
                        for (int j = 0; j < B.c; j++)
                                std::swap(B(col, j), B(piv, j));
                }
                for (int i = 0; i < n; i++) {
                        if (i == col)
                                continue;
                        const double f = A(i, col) / A(col, col);
                        if (f == 0.0)
                                continue;
                        for (int j = col; j < n; j++)
                                A(i, j) -= f * A(col, j);
                        for (int j = 0; j < B.c; j++)
                                B(i, j) -= f * B(col, j);
                }
        }
        for (int i = 0; i < n; i++)
                for (int j = 0; j < B.c; j++)
                        B(i, j) /= A(i, i);
        return B;
}

Mat expm(const Mat &A)
{
        double norm = 0.0;
        for (double v : A.a)
                norm = std::max(norm, std::fabs(v));
        norm *= A.r;

        int squarings = 0;
        while (norm > 0.5) {
                norm *= 0.5;
                squarings++;
        }
        const Mat As = std::ldexp(1.0, -squarings) * A;

        Mat result = Mat::eye(A.r);
        Mat term = Mat::eye(A.r);
        for (int k = 1; k <= 18; k++) {
                term = (1.0 / k) * (term * As);
                result = result + term;
        }
        for (int i = 0; i < squarings; i++)
                result = result * result;
        return result;
}

void c2d(const Mat &A, const Mat &B, double T, Mat &Phi, Mat &Gamma)
{
        const int n = A.r, m = B.c;
        // exp([[A, B], [0, 0]] T) = [[Phi, Gamma], [0, I]]
        Mat blk(n + m, n + m);
        for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++)
                        blk(i, j) = A(i, j) * T;
                for (int j = 0; j < m; j++)
                        blk(i, n + j) = B(i, j) * T;
        }
        const Mat e = expm(blk);
        Phi = Mat(n, n);
        Gamma = Mat(n, m);
        for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++)
                        Phi(i, j) = e(i, j);
                for (int j = 0; j < m; j++)
                        Gamma(i, j) = e(i, n + j);
        }
}

Mat dare(const Mat &A, const Mat &B, const Mat &Q, const Mat &R, Mat &P, double tol, int maxIter)
{
        const Mat At = transpose(A), Bt = transpose(B);
        Mat K;
        for (int it = 0; it < maxIter; it++) {
                const Mat PA = P * A;
                K = solve(R + Bt * (P * B), Bt * PA);
                Mat Pn = Q + At * (PA - (P * B) * K);
                // Keep P symmetric and measure the change.
                double diff = 0.0, scale = 0.0;
                for (int i = 0; i < Pn.r; i++)
                        for (int j = i; j < Pn.c; j++) {
                                const double s = 0.5 * (Pn(i, j) + Pn(j, i));
                                Pn(i, j) = Pn(j, i) = s;
                                diff = std::max(diff, std::fabs(s - P(i, j)));
                                scale = std::max(scale, std::fabs(s));
                        }
                P = Pn;
                if (diff <= tol * std::max(1.0, scale))
                        break;
        }
        return solve(R + Bt * (P * B), Bt * (P * A));
}

/* ------------------------------------------------------------------------- */
/* Plant model                                                                */
/* ------------------------------------------------------------------------- */

void linearise(const PendulumParams &p, Mat &A, Mat &B)
{
        // Linearisation of the equations in InvertedPendulum::operator()
        // around phi = 0, omega = 0 (sin(phi) ~ phi, cos(phi) ~ 1, omega^2 ~ 0).
        const double Jt = p.I + p.m * p.l * p.l;
        const double Mt = p.M + p.m;
        const double r = p.m * p.l * p.l / Jt;
        const double denV = Mt - p.m * r;
        const double denW = Jt * (Mt / p.m) - p.m * p.l * p.l;

        A = Mat(4, 4);
        B = Mat(4, 1);
        A(0, 1) = 1.0;
        A(1, 2) = p.m * g * r / denV;
        A(2, 3) = 1.0;
        A(3, 2) = Mt * g * p.l / denW;
        B(1, 0) = 1.0 / denV;
        B(3, 0) = p.l / denW;
}

void ControlHistory::add(unsigned long seq, double believedApplyTime, double u)
{
        entries.push_back({seq, believedApplyTime, u});
        if (entries.size() > maxEntries)
                entries.pop_front();
}

double ControlHistory::force_at(double t) const
{
        // The newest packet (highest sequence number) that has arrived by time t wins.
        for (auto it = entries.rbegin(); it != entries.rend(); ++it)
                if (it->time <= t)
                        return it->u;
        return 0.0;
}

std::vector<double> ControlHistory::breakpoints(double t0, double t1) const
{
        std::vector<double> bp;
        for (const Entry &e : entries)
                if (e.time > t0 && e.time < t1)
                        bp.push_back(e.time);
        std::sort(bp.begin(), bp.end());
        return bp;
}

double ControlHistory::past(unsigned i) const
{
        if (i >= entries.size())
                return 0.0;
        return entries[entries.size() - 1 - i].u;
}

pendulum_state_t propagate(const PendulumParams &p, const ControlHistory &hist, pendulum_state_t x, double t0,
                           double t1, double maxStep)
{
        if (t1 <= t0)
                return x;

        std::vector<double> edges = hist.breakpoints(t0, t1);
        edges.push_back(t1);

        state_sequence_t scratch;
        double t = t0;
        for (double edge : edges) {
                const double span = edge - t;
                if (span <= 0.0)
                        continue;
                const int steps = std::max(1, (int)std::ceil(span / maxStep));
                const double h = span / steps;
                // Constant force on this segment: evaluate in the middle to be robust against round-off.
                InvertedPendulum model(p.m, p.M, p.I, p.l, hist.force_at(t + 0.5 * span), x);
                for (int i = 0; i < steps; i++) {
                        scratch.clear();
                        model.simulate(h, scratch);
                }
                x = model.get_state();
                t = edge;
        }
        return x;
}

/* ------------------------------------------------------------------------- */
/* Controllers                                                                */
/* ------------------------------------------------------------------------- */

static double state_feedback(const pendulum_state_t &K, const pendulum_state_t &x)
{
        return -(K[0] * x[0] + K[1] * x[1] + K[2] * x[2] + K[3] * x[3]);
}

UncompensatedLQR::UncompensatedLQR(const pendulum_state_t &K) : K(K)
{
}

double UncompensatedLQR::control(unsigned long, double, const pendulum_state_t &sample, double)
{
        return state_feedback(K, sample);
}

PredictorLQR::PredictorLQR(const PendulumParams &p, const pendulum_state_t &K) : p(p), K(K)
{
}

double PredictorLQR::control(unsigned long seq, double tSample, const pendulum_state_t &sample, double predictedDelay)
{
        // The control value computed now will act on the cart from this time on (as far as we know).
        const double tApply = tSample + std::max(0.0, predictedDelay);

        // Forward-integrate the sampled state to tApply with the forces that are still
        // "in flight" or already applied, then use the predicted state for the feedback.
        const pendulum_state_t xPred = propagate(p, hist, sample, tSample, tApply);
        const double u = state_feedback(K, xPred);

        hist.add(seq, tApply, u);
        return u;
}

AugmentedLQR::AugmentedLQR(const PendulumParams &p, double Ts, double maxDelay, const Mat &Q, const Mat &R,
                           double delayGrid)
        : Q(Q), R(R), Ts(Ts), delayGrid(delayGrid)
{
        linearise(p, A, B);
        L = std::max(1, (int)std::ceil(maxDelay / Ts - 1e-9));
}

const Mat &AugmentedLQR::gain(double delay)
{
        delay = std::min(std::max(delay, 0.0), L * Ts);
        const long key = std::lround(delay / delayGrid);
        auto it = gains.find(key);
        if (it != gains.end())
                return it->second;

        const double tau = key * delayGrid;
        // tau = (ell - 1) Ts + tauFrac with 0 < tauFrac <= Ts
        int ell = std::max(1, (int)std::ceil(tau / Ts - 1e-9));
        ell = std::min(ell, L);
        const double tauFrac = std::min(Ts, std::max(0.0, tau - (ell - 1) * Ts));

        // Sampled model: x[k+1] = Phi x[k] + Gamma1 u[k-ell] + Gamma0 u[k-ell+1]
        // u[k-ell] acts during the first tauFrac of the period, u[k-ell+1] during the rest.
        Mat Phi, GammaFull, PhiRest, Gamma0, PhiFrac, GammaFrac;
        c2d(A, B, Ts, Phi, GammaFull);
        c2d(A, B, Ts - tauFrac, PhiRest, Gamma0);
        c2d(A, B, tauFrac, PhiFrac, GammaFrac);
        const Mat Gamma1 = PhiRest * GammaFrac;

        // Augmented state z = [x; u[k-1]; ...; u[k-L]]
        const int n = 4 + L;
        Mat Aa(n, n), Ba(n, 1), Qa(n, n);
        for (int i = 0; i < 4; i++) {
                for (int j = 0; j < 4; j++) {
                        Aa(i, j) = Phi(i, j);
                        Qa(i, j) = Q(i, j) * Ts;
                }
                Aa(i, 4 + ell - 1) += Gamma1(i, 0); // u[k-ell]
                if (ell >= 2)
                        Aa(i, 4 + ell - 2) += Gamma0(i, 0); // u[k-ell+1]
                else
                        Ba(i, 0) = Gamma0(i, 0); // u[k]
        }
        Ba(4, 0) = 1.0; // u[k] enters the shift register
        for (int i = 1; i < L; i++)
                Aa(4 + i, 4 + i - 1) = 1.0;

        Mat Ra = Ts * R;
        if (Pwarm.r != n)
                Pwarm = Qa;
        Mat P = Pwarm;
        Mat K = dare(Aa, Ba, Qa, Ra, P);
        Pwarm = P;

        return gains.emplace(key, K).first->second;
}

double AugmentedLQR::control(unsigned long seq, double tSample, const pendulum_state_t &sample, double predictedDelay)
{
        const Mat &K = gain(predictedDelay);

        double u = 0.0;
        for (int i = 0; i < 4; i++)
                u -= K(0, i) * sample[i];
        for (int i = 0; i < L; i++)
                u -= K(0, 4 + i) * hist.past(i);

        hist.add(seq, tSample + predictedDelay, u);
        return u;
}

KalmanPredictorLQR::KalmanPredictorLQR(const PendulumParams &p, const pendulum_state_t &K, double Ts, const Mat &W,
                                       const Mat &V)
        : PredictorLQR(p, K), initialised(false), tPrev(0.0)
{
        Mat A, B, Phi, Gamma;
        linearise(p, A, B);
        c2d(A, B, Ts, Phi, Gamma);

        // Dual Riccati equation for the a-priori error covariance (all four states are measured: C = I).
        const Mat C = Mat::eye(4);
        Mat P = W;
        dare(transpose(Phi), transpose(C), W, V, P);

        // Filter gain Lf = P C' (C P C' + V)^-1  ->  solve (C P C' + V)' Lf' = C P'
        Lf = transpose(solve(transpose(C * P * transpose(C) + V), C * transpose(P)));
        xHat = {0.0, 0.0, 0.0, 0.0};
}

double KalmanPredictorLQR::control(unsigned long seq, double tSample, const pendulum_state_t &sample,
                                   double predictedDelay)
{
        if (!initialised) {
                xHat = sample;
                initialised = true;
        } else {
                // Time update with the non-linear model and the believed input history ...
                const pendulum_state_t xPrior = propagate(p, hist, xHat, tPrev, tSample);
                // ... and measurement update with the steady-state gain.
                for (int i = 0; i < 4; i++) {
                        xHat[i] = xPrior[i];
                        for (int j = 0; j < 4; j++)
                                xHat[i] += Lf(i, j) * (sample[j] - xPrior[j]);
                }
        }
        tPrev = tSample;

        return PredictorLQR::control(seq, tSample, xHat, predictedDelay);
}
