#include "mpc/model.hpp"

namespace mpc {

double wrap_angle(double a)
{
    const double two_pi = 2.0 * kPi;
    a = std::fmod(a + kPi, two_pi);
    if (a < 0.0) {
        a += two_pi;
    }
    return a - kPi;
}

double unwrap_near(double a, double ref)
{
    return ref + wrap_angle(a - ref);
}

State discrete_step(const State& x, const Input& u, double dt, double beta)
{
    State out;
    rk4_step(x.data(), u.data(), dt, out.data(), beta);
    return out;
}

void linearize(const State& x, const Input& u, double dt, State* x_next, MatA* a, MatB* b,
               double beta)
{
    using D = Dual<NX + NU>;
    D xd[NX];
    D ud[NU];
    for (int i = 0; i < NX; ++i) {
        xd[i] = D::variable(x(i), i);
    }
    for (int j = 0; j < NU; ++j) {
        ud[j] = D::variable(u(j), NX + j);
    }
    D out[NX];
    rk4_step(xd, ud, dt, out, beta);
    for (int i = 0; i < NX; ++i) {
        (*x_next)(i) = out[i].v;
        for (int j = 0; j < NX; ++j) {
            (*a)(i, j) = out[i].d[j];
        }
        for (int j = 0; j < NU; ++j) {
            (*b)(i, j) = out[i].d[NX + j];
        }
    }
}

}  // namespace mpc
