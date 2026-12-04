#pragma once

#include <cmath>

namespace mpc {

/// Forward-mode automatic differentiation: a value and its derivatives with
/// respect to N inputs. Used to get exact Jacobians of the discretised model.
template <int N>
struct Dual {
    double v = 0.0;
    double d[N] = {};

    Dual() = default;
    Dual(double value) : v(value) {}  // NOLINT(google-explicit-constructor): constants mix freely

    static Dual variable(double value, int index)
    {
        Dual r(value);
        r.d[index] = 1.0;
        return r;
    }
};

template <int N>
Dual<N> operator+(const Dual<N>& a, const Dual<N>& b)
{
    Dual<N> r(a.v + b.v);
    for (int i = 0; i < N; ++i) {
        r.d[i] = a.d[i] + b.d[i];
    }
    return r;
}

template <int N>
Dual<N> operator-(const Dual<N>& a, const Dual<N>& b)
{
    Dual<N> r(a.v - b.v);
    for (int i = 0; i < N; ++i) {
        r.d[i] = a.d[i] - b.d[i];
    }
    return r;
}

template <int N>
Dual<N> operator-(const Dual<N>& a)
{
    Dual<N> r(-a.v);
    for (int i = 0; i < N; ++i) {
        r.d[i] = -a.d[i];
    }
    return r;
}

template <int N>
Dual<N> operator*(const Dual<N>& a, const Dual<N>& b)
{
    Dual<N> r(a.v * b.v);
    for (int i = 0; i < N; ++i) {
        r.d[i] = a.d[i] * b.v + a.v * b.d[i];
    }
    return r;
}

template <int N>
Dual<N> operator*(double s, const Dual<N>& a)
{
    Dual<N> r(s * a.v);
    for (int i = 0; i < N; ++i) {
        r.d[i] = s * a.d[i];
    }
    return r;
}

template <int N>
Dual<N> operator*(const Dual<N>& a, double s)
{
    return s * a;
}

template <int N>
Dual<N> operator+(const Dual<N>& a, double s)
{
    Dual<N> r = a;
    r.v += s;
    return r;
}

template <int N>
Dual<N> operator+(double s, const Dual<N>& a)
{
    return a + s;
}

template <int N>
Dual<N> sin(const Dual<N>& a)
{
    const double c = std::cos(a.v);
    Dual<N> r(std::sin(a.v));
    for (int i = 0; i < N; ++i) {
        r.d[i] = c * a.d[i];
    }
    return r;
}

template <int N>
Dual<N> cos(const Dual<N>& a)
{
    const double s = std::sin(a.v);
    Dual<N> r(std::cos(a.v));
    for (int i = 0; i < N; ++i) {
        r.d[i] = -s * a.d[i];
    }
    return r;
}

}  // namespace mpc
