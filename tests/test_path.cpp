#include <gtest/gtest.h>

#include <cmath>

#include "mpc/path.hpp"
#include "mpc/types.hpp"

using namespace mpc;

TEST(Path, StraightLine)
{
    Path p(1.0, 2.0, kPi / 2);
    p.straight(3.0);
    EXPECT_DOUBLE_EQ(p.length(), 3.0);
    const PathPoint e = p.at(3.0);
    EXPECT_NEAR(e.x, 1.0, 1e-12);
    EXPECT_NEAR(e.y, 5.0, 1e-12);
    EXPECT_NEAR(e.theta, kPi / 2, 1e-12);
    EXPECT_EQ(e.kappa, 0.0);
}

TEST(Path, QuarterArcLeftAndRight)
{
    Path left;
    left.arc(2.0, kPi / 2);
    EXPECT_NEAR(left.length(), kPi, 1e-12);
    PathPoint e = left.at(left.length());
    EXPECT_NEAR(e.x, 2.0, 1e-12);
    EXPECT_NEAR(e.y, 2.0, 1e-12);
    EXPECT_NEAR(e.theta, kPi / 2, 1e-12);
    EXPECT_NEAR(e.kappa, 0.5, 1e-12);

    Path right;
    right.arc(2.0, -kPi / 2);
    e = right.at(right.length());
    EXPECT_NEAR(e.x, 2.0, 1e-12);
    EXPECT_NEAR(e.y, -2.0, 1e-12);
    EXPECT_NEAR(e.theta, -kPi / 2, 1e-12);
    EXPECT_NEAR(e.kappa, -0.5, 1e-12);
}

TEST(Path, ContinuousAcrossSegments)
{
    Path p;
    p.straight(1.3).arc(0.7, 1.1).straight(0.45).arc(1.5, -2.0).straight(2.0);
    double prev_x = 0.0;
    double prev_y = 0.0;
    double prev_th = 0.0;
    for (double s = 0.0; s <= p.length(); s += 0.001) {
        const PathPoint pt = p.at(s);
        if (s > 0.0) {
            const double step = std::hypot(pt.x - prev_x, pt.y - prev_y);
            EXPECT_NEAR(step, 0.001, 1e-6) << "s = " << s;
            EXPECT_LT(std::fabs(pt.theta - prev_th), 0.002) << "s = " << s;
        }
        prev_x = pt.x;
        prev_y = pt.y;
        prev_th = pt.theta;
    }
}

TEST(Path, ProjectionRecoversArcLengthAndOffset)
{
    Path p;
    p.straight(2.0).arc(1.0, kPi / 2).straight(1.0).arc(0.6, -kPi);
    for (double s = 0.05; s < p.length() - 0.05; s += 0.137) {
        for (double off : {-0.3, -0.05, 0.0, 0.1, 0.25}) {
            const PathPoint pt = p.at(s);
            // stay inside the arcs' centres
            if (pt.kappa != 0.0 && std::fabs(off) >= 0.5 / std::fabs(pt.kappa)) {
                continue;
            }
            const double px = pt.x - std::sin(pt.theta) * off;
            const double py = pt.y + std::cos(pt.theta) * off;
            const double sp = p.project(px, py, s - 0.4, s + 0.4);
            EXPECT_NEAR(sp, s, 1e-9) << "s = " << s << " off = " << off;
            EXPECT_NEAR(p.lateral_offset(px, py, sp), off, 1e-9);
        }
    }
}

TEST(Path, WindowSelectsBranchOfFigureEight)
{
    // Two full circles in opposite directions cross at the origin.
    Path p;
    p.arc(1.5, 2 * kPi).arc(1.5, -2 * kPi);
    const double half = p.length() / 2;
    EXPECT_NEAR(p.project(0.01, 0.0, 0.0, 0.5), 0.01, 1e-3);
    EXPECT_NEAR(p.project(0.01, 0.0, half - 0.2, half + 0.3), half + 0.01, 1e-3);
}

TEST(Path, ClampsOutsideRange)
{
    Path p;
    p.straight(1.0);
    EXPECT_NEAR(p.project(-1.0, 0.3), 0.0, 1e-12);
    EXPECT_NEAR(p.project(5.0, 0.0), 1.0, 1e-12);
    EXPECT_NEAR(p.at(7.0).x, 1.0, 1e-12);
}
