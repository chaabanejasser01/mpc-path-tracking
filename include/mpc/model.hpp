#pragma once

#include <cmath>

#include "mpc/autodiff.hpp"
#include "mpc/types.hpp"

namespace mpc {

/// Continuous-time prediction model: a unicycle whose linear and angular
/// velocities are integrated from acceleration inputs.
///   x' = v cos(theta),  y' = v sin(theta),  theta' = w + beta v,  v' = a,  w' = alpha
/// beta is a curvature bias [1/m]: unequal wheel radii make the base turn
/// slightly while it is commanded to drive straight.
template <typename T>
inline void unicycle_rhs(const T* x, const T* u, double beta, T* dx)
{
    using std::cos;
    using std::sin;
    dx[IX] = x[IV] * cos(x[ITH]);
    dx[IY] = x[IV] * sin(x[ITH]);
    dx[ITH] = x[IW] + beta * x[IV];
    dx[IV] = u[IA];
    dx[IW] = u[IALPHA];
}

/// One explicit Runge-Kutta 4 step with the input held constant over dt.
template <typename T>
inline void rk4_step(const T* x, const T* u, double dt, T* out, double beta = 0.0)
{
    T k1[NX];
    T k2[NX];
    T k3[NX];
    T k4[NX];
    T tmp[NX];
    unicycle_rhs(x, u, beta, k1);
    for (int i = 0; i < NX; ++i) {
        tmp[i] = x[i] + (0.5 * dt) * k1[i];
    }
    unicycle_rhs(tmp, u, beta, k2);
    for (int i = 0; i < NX; ++i) {
        tmp[i] = x[i] + (0.5 * dt) * k2[i];
    }
    unicycle_rhs(tmp, u, beta, k3);
    for (int i = 0; i < NX; ++i) {
        tmp[i] = x[i] + dt * k3[i];
    }
    unicycle_rhs(tmp, u, beta, k4);
    for (int i = 0; i < NX; ++i) {
        out[i] = x[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
}

/// Discrete-time model x+ = f(x, u).
State discrete_step(const State& x, const Input& u, double dt, double beta = 0.0);

/// Discrete-time model and its exact Jacobians A = df/dx, B = df/du
/// (forward-mode automatic differentiation through the RK4 step).
void linearize(const State& x, const Input& u, double dt, State* x_next, MatA* a, MatB* b,
               double beta = 0.0);

}  // namespace mpc
