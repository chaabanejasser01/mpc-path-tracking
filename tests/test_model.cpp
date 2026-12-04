#include <gtest/gtest.h>

#include <cmath>
#include <random>

#include "mpc/model.hpp"

using namespace mpc;

TEST(Angles, WrapAndUnwrap)
{
    EXPECT_NEAR(wrap_angle(3.0 * kPi), -kPi, 1e-12);
    EXPECT_NEAR(wrap_angle(-0.5), -0.5, 1e-12);
    EXPECT_NEAR(wrap_angle(2.0 * kPi + 0.25), 0.25, 1e-12);
    EXPECT_NEAR(unwrap_near(0.1, 4.0 * kPi), 4.0 * kPi + 0.1, 1e-12);
    EXPECT_NEAR(unwrap_near(-3.1, 3.1), 2.0 * kPi - 3.1, 1e-12);
}

TEST(Model, Rk4MatchesExactCircle)
{
    // With zero accelerations the robot drives on a circle of radius v/w.
    const double v = 0.8;
    const double w = 1.3;
    State x;
    x << 1.0, -2.0, 0.4, v, w;
    const State x0 = x;
    const double dt = 0.05;
    for (int k = 0; k < 200; ++k) {
        x = discrete_step(x, Input::Zero(), dt);
    }
    const double t = 200 * dt;
    const double th = x0(ITH) + w * t;
    EXPECT_NEAR(x(IX), x0(IX) + v / w * (std::sin(th) - std::sin(x0(ITH))), 1e-8);
    EXPECT_NEAR(x(IY), x0(IY) - v / w * (std::cos(th) - std::cos(x0(ITH))), 1e-8);
    EXPECT_NEAR(x(ITH), th, 1e-12);
    EXPECT_NEAR(x(IV), v, 1e-12);
    EXPECT_NEAR(x(IW), w, 1e-12);
}

TEST(Model, AccelerationsIntegrateExactly)
{
    State x = State::Zero();
    Input u;
    u << 0.5, -1.0;
    x = discrete_step(x, u, 0.1);
    EXPECT_NEAR(x(IV), 0.05, 1e-15);
    EXPECT_NEAR(x(IW), -0.1, 1e-15);
    EXPECT_NEAR(x(ITH), -0.5 * 1.0 * 0.01, 1e-15);
}

TEST(Model, CurvatureBiasTurnsWhileDrivingStraight)
{
    // Commanded straight (w = 0), the biased base drives a circle of
    // curvature beta.
    const double beta = -0.04;
    State x;
    x << 0.0, 0.0, 0.0, 0.5, 0.0;
    for (int k = 0; k < 100; ++k) {
        x = discrete_step(x, Input::Zero(), 0.05, beta);
    }
    const double th = beta * 0.5 * 5.0;
    EXPECT_NEAR(x(ITH), th, 1e-12);
    EXPECT_NEAR(x(IX), std::sin(th) / beta, 1e-9);
    EXPECT_NEAR(x(IY), (1.0 - std::cos(th)) / beta, 1e-9);
}

TEST(Model, AutodiffJacobiansMatchFiniteDifferences)
{
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    const double dt = 0.05;
    for (int trial = 0; trial < 50; ++trial) {
        State x;
        Input u;
        x << 3 * uni(rng), 3 * uni(rng), 4 * uni(rng), uni(rng), 2 * uni(rng);
        u << uni(rng), 3 * uni(rng);
        const double beta = 0.05 * uni(rng);
        auto f = [&](const State& xs, const Input& us) { return discrete_step(xs, us, dt, beta); };
        State xn;
        MatA a;
        MatB b;
        linearize(x, u, dt, &xn, &a, &b, beta);
        EXPECT_LT((xn - f(x, u)).norm(), 1e-14);

        const double h = 1e-6;
        for (int j = 0; j < NX; ++j) {
            State xp = x;
            State xm = x;
            xp(j) += h;
            xm(j) -= h;
            const State col = (f(xp, u) - f(xm, u)) / (2 * h);
            EXPECT_LT((col - a.col(j)).cwiseAbs().maxCoeff(), 1e-8) << "A column " << j;
        }
        for (int j = 0; j < NU; ++j) {
            Input up = u;
            Input um = u;
            up(j) += h;
            um(j) -= h;
            const State col = (f(x, up) - f(x, um)) / (2 * h);
            EXPECT_LT((col - b.col(j)).cwiseAbs().maxCoeff(), 1e-8) << "B column " << j;
        }
    }
}
