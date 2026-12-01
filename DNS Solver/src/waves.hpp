// waves.hpp -- linear inertia-gravity plane waves on the f-plane.
// Convention: q = Re[ qhat * exp(i(k.x - omega t)) ],  buoyancy b = -g rho / rho0.
#pragma once
#include <array>
#include <cmath>
#include <complex>

struct WavePolarization { std::complex<double> u, v, w, b, p; };

// frequency of wavevector k
inline double igwFrequency(const std::array<double, 3>& k, double f, double N2) {
    const double kh2 = k[0] * k[0] + k[1] * k[1], K2 = kh2 + k[2] * k[2];
    return std::sqrt((N2 * kh2 + f * f * k[2] * k[2]) / K2);
}

// polarization relations for unit vertical-velocity amplitude (what = 1)
inline WavePolarization igwPolarization(const std::array<double, 3>& k, double omega, double f, double N2) {
    using C = std::complex<double>;
    const C I(0, 1);
    const double kh2 = k[0] * k[0] + k[1] * k[1], d = omega * omega - f * f;
    WavePolarization q;
    q.w = 1.0;
    q.p = -k[2] * d / (omega * kh2);
    q.u = q.p * (omega * k[0] + I * f * k[1]) / d;
    q.v = q.p * (omega * k[1] - I * f * k[0]) / d;
    q.b = -I * N2 / omega;
    return q;
}

// group velocity d omega / d k
inline std::array<double, 3> igwGroupVelocity(const std::array<double, 3>& k, double omega, double f, double N2) {
    const double K2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
    return {(N2 * k[0] - omega * omega * k[0]) / (omega * K2),
            (N2 * k[1] - omega * omega * k[1]) / (omega * K2),
            (f * f * k[2] - omega * omega * k[2]) / (omega * K2)};
}

// carrier wavevector of a beam: horizontal wavenumber kh, horizontal propagation
// azimuth az (rad), vertical direction dir = +1 (Cg_z > 0) or -1.
inline std::array<double, 3> beamWavevector(double omega, double kh, double az, int dir, double f, double N2) {
    const double m = kh * std::sqrt((N2 - omega * omega) / (omega * omega - f * f));
    return {kh * std::cos(az), kh * std::sin(az), -dir * m};   // Cg_z and k_z have opposite signs
}
