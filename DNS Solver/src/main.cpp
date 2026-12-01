// main.cpp -- IGWBeamDNS: parallel pseudospectral solver for the rotating, stratified
// Boussinesq equations with virtual wave makers, for colliding inertia-gravity wave beams.
//
//   du/dt + u.grad u + f z x u = -grad p + b z + nu lap u + F_u - s(x) u
//   db/dt + u.grad b + N^2 w   = kappa lap b + F_b - s(x) b,         div u = 0
//
// b = -g rho/rho0 is the buoyancy perturbation, s(x) a sponge (Rayleigh damping) and F
// the wave-maker forcing. Space: Fourier in x and y (2/3-rule dealiasing), Legendre- or
// Chebyshev-Gauss-Lobatto collocation in z with boundary conditions imposed by penalty.
// Walls at z = +-Lz/2: free slip in the Laplacian formulation (n.grad u = 0 for the
// tangential components, w = 0; exact for flat walls) and b = 0.
// Time: the explicit fractional-step (velocity-projection) formulation of Karniadakis,
// Israeli & Orszag (1991), as written by Diamantopoulos, Diamessis & Stastna (2021):
//   (1) explicit advective step   uhat  = sum a_j u^{n-j} + dt sum b_j N(u^{n-j})
//   (2) pressure step             lap p = div(uhat)/dt,   uhat2 = uhat - dt grad p
//   (3) viscous step              -alpha lap u^{n+1} + u^{n+1} = f,  alpha = nu dt/g0, f = uhat2/g0
// and the same advective + scalar Helmholtz steps for the buoyancy. N(u) contains the
// nonlinear, Coriolis, buoyancy, sponge and wave-maker terms.
// Wave makers: the virtual forcing pedal of Zhou & Diamessis (2013) and Aksu (2017,
// Appendix A), extended to three dimensions, or a polarized body force.
//
// Units are free; the examples use N = 1 and the horizontal wavelength lambda_x = 1.

#include "params.hpp"
#include "cheb.hpp"
#include "layout.hpp"
#include "waves.hpp"
#include <cblas.h>
#include <mpi.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using std::vector;
using V3 = std::array<double, 3>;

namespace {

const cplx I(0.0, 1.0);

struct Beam {
    double omega, sigma, len, amp, F0, ramp, dist;
    V3 k, cg, xc, xg;
    WavePolarization pol;
    std::string profile = "gauss";
    std::string model;       // "pedal" (Zhou & Diamessis 2013; Aksu 2017) or "polarized"
    double UfT = 0, proj = 1, viscAmp = 1;
    bool focus = false;
    cplx focusFactor = 1.0;
    vector<cplx> C[4];       // forcing of u, v, w, b:  F_q = R(t) Re[C_q(x) exp(-i omega t)]
};

struct Harmonics {
    vector<double> omega;
    double t1 = 0, t2 = 0, wsum = 0;
    vector<vector<cplx>> acc;  // [freq*5 + field], field = u,v,w,b,p
    vector<bool> keep;         // accumulated fields
};

// time-resolved harmonics: Hann-weighted projections at one frequency over successive, overlapping
// windows [t0_k, t0_k + T], t0_k = t1 + k*stride, written as seg_<field>_<k>.c64 (single precision)
struct Segments {
    double omega = 0, T = 0, stride = 0, t1 = 0, t2 = 0;
    vector<int> fields;                     // 0..4 = u, v, w, b, p
    int nslot = 0;
    vector<long> win;                       // window index held by each slot (-1: free)
    vector<double> wsum;
    vector<vector<vector<cplx>>> acc;       // [slot][field]
};

double dot3(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

}  // namespace

class Solver {
public:
    Solver(const Params& prm, MPI_Comm comm);
    void run();

private:
    const Params& P;
    Layout L;
    ChebGrid G;
    PenaltyOperator opD, opN;
    vector<double> Fz;            // Chebyshev filter matrix (nodal)
    bool useFilter = true;
    int Nz, nfield = 4;
    double f, N2, nu, kap, dt, Lz;
    int order, nsteps, nlog, nsnap, nckpt;
    bool linear;
    double t = 0; long step = 0; long startLevels = 0;   // history levels already available
    std::string out;
    std::ofstream log;

    vector<cplx> q[3][4], Nh[3][4], p, hat[4], tmp, tmp2, prod[13];
    vector<double> phys[4], pphys, pp[13], sponge;
    vector<Beam> beams;
    Harmonics H;
    Segments S;
    bool modeTest = false; double modeA = 0, modeKx = 0, modeKy = 0, modeM = 0, modeOm = 0;

    // ---- helpers
    void gemm(const vector<double>& M, const cplx* X, cplx* Y);
    void solve(const PenaltyOperator& op, double shift, const cplx* X, cplx* Y);
    void dz(const cplx* X, cplx* Y) { gemm(G.D, X, Y); }
    void mask(vector<cplx>& a);
    double xg(int i) const { return L.Lx * i / L.Nx; }
    double yg(int j) const { return L.Ly * j / L.Ny; }
    double zg(int zl) const { return G.z[L.z0 + zl]; }
    size_t pidx(int zl, int j, int i) const { return (size_t(zl) * L.Ny + j) * L.Nx + i; }

    void setupBeams();
    void setupSponge();
    void setupHarmonics();
    void setupSegments();
    void accumulateSegments();
    void initialCondition();
    void exactMode(double time, int field, vector<double>& outv);
    double ramp(const Beam& b) const { return b.ramp > 0 ? 1.0 - std::exp(-(t / b.ramp) * (t / b.ramp)) : 1.0; }

    void stepOnce();
    void diagnostics();
    void writeField3D(const vector<double>& a, const std::string& name, bool single);
    void writeComplex3D(const vector<cplx>& a, const std::string& name);
    void writeComplex3Df(const vector<cplx>& a, double scale, const std::string& name);
    void writeMeta();
    void checkpoint(bool write);
    void say(const std::string& s) { if (L.rank == 0) { std::cout << s << std::endl; log << s << std::endl; } }
};

Solver::Solver(const Params& prm, MPI_Comm comm) : P(prm) {
    out = P.str("output_dir", "out");
    const int Nx = P.integer("Nx"), Ny = P.integer("Ny");
    Nz = P.integer("Nz");
    Lz = P.num("Lz");
    L.init(comm, Nx, Ny, Nz + 1, P.num("Lx"), P.num("Ly"));
    const std::string zb = P.str("z_basis", "legendre");
    if (zb != "legendre" && zb != "chebyshev") throw std::runtime_error("z_basis must be legendre or chebyshev");
    G.build(Nz, Lz, zb == "legendre" ? Basis::Legendre : Basis::Chebyshev);
    opD.build(G, BC::Dirichlet, P.num("penalty_dirichlet", 1.0));
    opN.build(G, BC::Neumann, P.num("penalty_neumann", 1.0));
    useFilter = P.integer("filter", 1) != 0;
    if (useFilter)
        Fz = chebFilterMatrix(G, P.num("filter_alpha", 36.0), P.integer("filter_order", 16),
                              P.num("filter_cutoff", 0.65));
    f = P.num("f", 0.0); N2 = std::pow(P.num("N", 1.0), 2);
    nu = P.num("nu"); kap = P.num("kappa", nu); dt = P.num("dt");
    order = P.integer("order", 3); nsteps = P.integer("nsteps");
    nlog = P.integer("log_every", 50); nsnap = P.integer("snapshot_every", 0);
    nckpt = P.integer("checkpoint_every", 0);
    linear = P.integer("linear", 0) != 0;
    if (L.rank == 0) {
        std::string cmd = "mkdir -p " + out;
        if (std::system(cmd.c_str()) != 0) throw std::runtime_error("cannot create output directory");
        log.open(out + "/log.txt", std::ios::app);
    }
    MPI_Barrier(comm);
    const size_t ns = L.nspec(), np = L.nphys();
    for (int lv = 0; lv < 3; ++lv)
        for (int k = 0; k < 4; ++k) { q[lv][k].assign(ns, 0.0); Nh[lv][k].assign(ns, 0.0); }
    p.assign(ns, 0.0); tmp.assign(ns, 0.0); tmp2.assign(ns, 0.0);
    for (int k = 0; k < 4; ++k) { hat[k].assign(ns, 0.0); phys[k].assign(np, 0.0); }
    for (int k = 0; k < 13; ++k) { prod[k].assign(ns, 0.0); pp[k].assign(np, 0.0); }
    pphys.assign(np, 0.0);
    setupSponge();
    setupBeams();
    setupHarmonics();
    setupSegments();
    initialCondition();
    if (P.integer("restart", 0)) checkpoint(false);
    writeMeta();
    std::ostringstream s;
    s << "IGWBeamDNS: " << Nx << " x " << Ny << " x " << Nz + 1 << " points on " << L.nproc
      << " ranks, dt = " << dt << ", nu = " << nu << ", kappa = " << kap << ", f = " << f
      << ", N = " << std::sqrt(N2) << (linear ? " (linear)" : "") << ", z: " << G.name();
    say(s.str());
    s.str(""); s << "  penalty: tau_D = " << opD.tau << " (c = " << opD.c << "), tau_N = " << opN.tau << " (c = " << opN.c << ")"
                 << ", Neumann null eigenvalue index " << opN.nullIndex;
    say(s.str());
}

// Y = M X along z for every column (M is (Nz+1)x(Nz+1) row-major); one BLAS call.
void Solver::gemm(const vector<double>& M, const cplx* X, cplx* Y) {
    const int m = 2 * int(L.ncol()), n = Nz + 1;
    if (m == 0) return;
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, m, n, n, 1.0,
                reinterpret_cast<const double*>(X), m, M.data(), n, 0.0, reinterpret_cast<double*>(Y), m);
}

// Solve (A - (k^2 + shift)) Y = X for every column, A = penalized D2 = V diag(lam) V^-1.
void Solver::solve(const PenaltyOperator& op, double shift, const cplx* X, cplx* Y) {
    const size_t nc = L.ncol();
    gemm(op.Vinv, X, tmp2.data());
    for (int i = 0; i <= Nz; ++i) {
        cplx* r = tmp2.data() + size_t(i) * nc;
        for (size_t c = 0; c < nc; ++c) {
            const double d = op.lam[i] - (L.k2[c] + shift);
            r[c] = (i == op.nullIndex && L.k2[c] + shift == 0.0) ? 0.0 : r[c] / d;
        }
    }
    gemm(op.V, tmp2.data(), Y);
}

void Solver::mask(vector<cplx>& a) {
    const size_t nc = L.ncol();
    for (int i = 0; i <= Nz; ++i)
        for (size_t c = 0; c < nc; ++c)
            if (!L.keep[c]) a[size_t(i) * nc + c] = 0.0;
}

void Solver::setupSponge() {
    sponge.assign(L.nphys(), 0.0);
    const double s0 = P.num("sponge_strength", 0.0);
    const double wx = P.num("sponge_x", 0.0), wy = P.num("sponge_y", 0.0), wz = P.num("sponge_z", 0.0);
    auto prof = [](double d, double w) {          // d: distance from the boundary
        if (w <= 0 || d >= w) return 0.0;
        const double s = 1.0 - d / w;            // 1 at the boundary, 0 at the inner edge
        return s * s * (3.0 - 2.0 * s);          // smooth step
    };
    for (int zl = 0; zl < L.zc; ++zl)
        for (int j = 0; j < L.Ny; ++j)
            for (int i = 0; i < L.Nx; ++i) {
                const double x = xg(i), y = yg(j), z = zg(zl);
                double s = std::max({prof(std::min(x, L.Lx - x), wx), prof(std::min(y, L.Ly - y), wy),
                                     prof(0.5 * Lz - std::fabs(z), wz)});
                sponge[pidx(zl, j, i)] = s0 * s;
            }
}

void Solver::setupBeams() {
    const int nb = P.integer("nbeams", 0);
    const V3 xc = {P.num("collision_x", 0.5 * L.Lx), P.num("collision_y", 0.5 * L.Ly), P.num("collision_z", 0.0)};
    for (int ib = 1; ib <= nb; ++ib) {
        auto key = [&](const std::string& s) { return "beam" + std::to_string(ib) + "_" + s; };
        Beam b;
        b.omega = P.num(key("omega"));
        const double kh = P.num(key("kh"));
        const double az = P.num(key("azimuth_deg")) * M_PI / 180.0;
        const int dir = P.integer(key("dir"));
        b.sigma = P.num(key("sigma")); b.len = P.num(key("length"), b.sigma);
        b.amp = P.num(key("amp")); b.ramp = P.num(key("ramp"), 0.0);
        b.dist = P.num(key("distance"));
        b.k = beamWavevector(b.omega, kh, az, dir, f, N2);
        b.cg = igwGroupVelocity(b.k, b.omega, f, N2);
        b.pol = igwPolarization(b.k, b.omega, f, N2);
        const double cgm = std::sqrt(dot3(b.cg, b.cg));
        const V3 ch = {b.cg[0] / cgm, b.cg[1] / cgm, b.cg[2] / cgm};
        b.xc = xc;
        for (int d = 0; d < 3; ++d) b.xg[d] = xc[d] - ch[d] * b.dist;
        b.model = P.str(key("model"), P.str("wavemaker", "pedal"));
        const double nuA = 0.5 * (nu + kap);           // viscous decay rate of the amplitude / |k|^2
        b.viscAmp = P.integer(key("viscous_compensation"), P.integer("viscous_compensation", 1))
                        ? std::exp(nuA * dot3(b.k, b.k) * b.dist / cgm) : 1.0;
        for (int q = 0; q < 4; ++q) b.C[q].assign(L.nphys(), 0.0);
        if (b.model == "pedal") {
            // Virtual forcing pedal (Zhou & Diamessis 2013; Aksu 2017, Eqs. A1-A4) in the frame
            // (xi along the horizontal wavevector, eta across it, z), phase phi = k.(x - xc) - omega t:
            //   F_w   = (Uf/T) F cos(phi)
            //   F_xi  = (Uf/T) [ -(kz/kh) F cos(phi) - (1/kh) dF/dz sin(phi) + (kz/kh^2) dF/dxi sin(phi) ]
            //   F_b   = (Uf/T) (N^2/omega) F sin(phi)       (F_rho = -(rho0/g) F_b)
            //   F     = exp[-xi^2/(2 sx^2) - eta^2/(2 sy^2) - z^2/(2 sz^2)]  centred on the pedal.
            // The momentum forcing is solenoidal to first order in 1/(k sigma); the density
            // forcing is in phase with the free-wave density, which selects the beam along +Cg.
            const double sx = P.num(key("pedal_sx"), b.sigma), sy = P.num(key("pedal_sy"), b.sigma),
                         sz = P.num(key("pedal_sz"), b.sigma);
            const V3 xi = {std::cos(az), std::sin(az), 0.0}, eta = {-std::sin(az), std::cos(az), 0.0};
            // projection of the leading-order forcing vector on the free wave (energy inner product)
            const cplx qf[4] = {-b.k[2] / kh * xi[0], -b.k[2] / kh * xi[1], 1.0, -I * N2 / b.omega};
            const cplx qw[4] = {b.pol.u, b.pol.v, b.pol.w, b.pol.b};
            cplx num = 0.0; double den = 0.0;
            for (int q = 0; q < 4; ++q) {
                const double wq = q == 3 ? 1.0 / N2 : 1.0;
                num += wq * std::conj(qw[q]) * qf[q]; den += wq * std::norm(qw[q]);
            }
            b.proj = std::abs(num / den);
            // steady envelope equation along the ray through the pedal centre:
            //   |Cg| dA/ds = proj (Uf/T) F   =>   A0 = proj (Uf/T) sqrt(2 pi) / sqrt(ch.S^-1.ch) / |Cg|
            const double sinv = std::pow(dot3(ch, xi) / sx, 2) + std::pow(dot3(ch, eta) / sy, 2) + std::pow(ch[2] / sz, 2);
            b.UfT = b.amp * b.viscAmp * cgm * std::sqrt(sinv) / (std::sqrt(2.0 * M_PI) * b.proj);
            // transverse profile of the generated beam: "gauss" (default, isotropic Gaussian pedal),
            // or a pedal separable in the ray frame, F = g(r_perp) exp[-s^2/(2 len^2)], with
            //   "sech":       g = sech(r_perp/a),          a = 0.716 sigma
            //   "supergauss": g = exp[-(r_perp/b)^4/2],    b = pi^(1/4) sigma
            //   "sheet":      g = exp[-n^2/(2 sigma^2) - eta^2/(2 sigma_h^2)], n across the ray in its
            //                 vertical plane, eta horizontal across it (sigma_h = 0: uniform in eta)
            // (same second moment of g^2 as the Gaussian); the generated beam has the profile g.
            b.profile = P.str(key("profile"), "gauss");
            const double sa = 0.7159355955503839 * b.sigma, sb = std::pow(M_PI, 0.25) * b.sigma;
            V3 nh = {eta[1] * ch[2] - eta[2] * ch[1], eta[2] * ch[0] - eta[0] * ch[2], eta[0] * ch[1] - eta[1] * ch[0]};
            if (b.profile != "gauss") b.UfT = b.amp * b.viscAmp * cgm / (std::sqrt(2.0 * M_PI) * b.len * b.proj);
            // focused wave maker (beamI_focus = 1, Gaussian pedal only): the horizontal width across the
            // ray is made complex, q_p = sy^2 - i omega_zz d/|Cg|, so that the lateral dispersion between
            // the pedal and the collision point (q -> q + i omega_zz s/|Cg|) brings the beam back to the
            // real Gaussian of width sy at the collision point (beam waist), with the w amplitude amp there.
            cplx qeta = sy * sy;
            b.focus = P.integer(key("focus"), 0) != 0;
            // sech and super-Gaussian wave makers focused at the collision point: the transverse
            // profile g(n, zeta) (n across the ray in its vertical plane, zeta horizontal across it)
            // is propagated back over d with the lateral dispersion, g_f = F^-1[F[g](p) e^{i a p^2/2}],
            // a = omega_zz d/|Cg| (the same as the complex width of the focused Gaussian), and tabulated
            vector<cplx> tabG, tabGn, tabGz;  int tNn = 0, tNz = 0;  double tdn = 0, tdz = 0, tn0 = 0, tz0 = 0;
            if (b.focus && (b.profile == "sech" || b.profile == "supergauss")) {
                const double hk = 1e-3 * std::sqrt(dot3(b.k, b.k));
                V3 kp = b.k, km = b.k;
                for (int d = 0; d < 3; ++d) { kp[d] += hk * eta[d]; km[d] -= hk * eta[d]; }
                const double wzz = (igwFrequency(kp, f, N2) - 2.0 * b.omega + igwFrequency(km, f, N2)) / (hk * hk);
                const double aa = wzz * b.dist / cgm;
                tNn = 241; tNz = 512; tn0 = -6.0 * b.sigma; tdn = -2.0 * tn0 / (tNn - 1);
                const double Lz_ = 24.0 * b.sigma; tz0 = -0.5 * Lz_; tdz = Lz_ / tNz;
                tabG.assign(size_t(tNn) * tNz, 0.0); tabGn = tabG; tabGz = tabG;
                vector<cplx> row(tNz), sp(tNz), out(tNz), outz(tNz);
                for (int jn = 0; jn < tNn; ++jn) {
                    const double n = tn0 + jn * tdn;
                    for (int jz = 0; jz < tNz; ++jz) {
                        const double z_ = tz0 + jz * tdz, rr = std::sqrt(n * n + z_ * z_);
                        double g;
                        if (b.profile == "sech") g = 1.0 / std::cosh(rr / sa);
                        else { const double q = rr / sb; g = std::exp(-0.5 * q * q * q * q); }
                        row[jz] = g;
                    }
                    for (int m = 0; m < tNz; ++m) {            // DFT (zeta -> p), p_m = 2 pi m'/L
                        cplx acc = 0.0; const int mm = m < tNz / 2 ? m : m - tNz; const double p = 2 * M_PI * mm / Lz_;
                        for (int jz = 0; jz < tNz; ++jz) acc += row[jz] * std::exp(-I * p * (tz0 + jz * tdz));
                        sp[m] = acc * std::exp(I * 0.5 * aa * p * p);
                    }
                    for (int jz = 0; jz < tNz; ++jz) {
                        cplx acc = 0.0, accz = 0.0; const double z_ = tz0 + jz * tdz;
                        for (int m = 0; m < tNz; ++m) {
                            const int mm = m < tNz / 2 ? m : m - tNz; const double p = 2 * M_PI * mm / Lz_;
                            const cplx e_ = sp[m] * std::exp(I * p * z_);
                            acc += e_; accz += I * p * e_;
                        }
                        tabG[size_t(jn) * tNz + jz] = acc / double(tNz); tabGz[size_t(jn) * tNz + jz] = accz / double(tNz);
                    }
                }
                for (int jn = 0; jn < tNn; ++jn)
                    for (int jz = 0; jz < tNz; ++jz) {
                        const int a1 = std::max(jn - 1, 0), a2 = std::min(jn + 1, tNn - 1);
                        tabGn[size_t(jn) * tNz + jz] = (tabG[size_t(a2) * tNz + jz] - tabG[size_t(a1) * tNz + jz]) / ((a2 - a1) * tdn);
                    }
            }
            if (b.focus && b.profile == "gauss") {
                const double hk = 1e-3 * std::sqrt(dot3(b.k, b.k));
                V3 kp = b.k, km = b.k;
                for (int d = 0; d < 3; ++d) { kp[d] += hk * eta[d]; km[d] -= hk * eta[d]; }
                const double wzz = (igwFrequency(kp, f, N2) - 2.0 * b.omega + igwFrequency(km, f, N2)) / (hk * hk);
                qeta = cplx(sy * sy, -wzz * b.dist / cgm);
                b.focusFactor = std::sqrt(cplx(sy * sy) / qeta);
            }
            for (int zl = 0; zl < L.zc; ++zl)
                for (int j = 0; j < L.Ny; ++j)
                    for (int i = 0; i < L.Nx; ++i) {
                        V3 r = {xg(i) - b.xg[0], yg(j) - b.xg[1], zg(zl) - b.xg[2]};
                        r[0] -= L.Lx * std::round(r[0] / L.Lx);       // nearest periodic image
                        r[1] -= L.Ly * std::round(r[1] / L.Ly);
                        const double a = dot3(r, xi), e = dot3(r, eta), zz = r[2];
                        cplx F, Fxi, Fz;
                        if (b.profile == "gauss") {
                            F = std::exp(-0.5 * (a * a / (sx * sx) + zz * zz / (sz * sz))) * std::exp(-0.5 * e * e / qeta) * b.focusFactor;
                            Fxi = -a / (sx * sx) * F; Fz = -zz / (sz * sz) * F;
                        } else {
                            const double s_ = dot3(r, ch);
                            const V3 rp = {r[0] - s_ * ch[0], r[1] - s_ * ch[1], r[2] - s_ * ch[2]};
                            const double gs = std::exp(-0.5 * s_ * s_ / (b.len * b.len));
                            double g, dg;                      // g and the gradient factor: grad g = dg * rp_dir
                            V3 gd = {0, 0, 0};
                            if (!tabG.empty()) {               // focused sech / super-Gaussian: tabulated g_f(n, zeta)
                                const double n = dot3(rp, nh), z_ = dot3(rp, eta);
                                const double fn = (n - tn0) / tdn, fz = (z_ - tz0) / tdz;
                                cplx gc = 0.0, gn = 0.0, gz = 0.0;
                                if (fn >= 0 && fn < tNn - 1 && fz >= 0 && fz < tNz - 1) {
                                    const int i0 = int(fn), j0 = int(fz); const double wn = fn - i0, wz_ = fz - j0;
                                    auto bil = [&](const vector<cplx>& T) {
                                        return (1 - wn) * ((1 - wz_) * T[size_t(i0) * tNz + j0] + wz_ * T[size_t(i0) * tNz + j0 + 1])
                                             + wn * ((1 - wz_) * T[size_t(i0 + 1) * tNz + j0] + wz_ * T[size_t(i0 + 1) * tNz + j0 + 1]);
                                    };
                                    gc = bil(tabG); gn = bil(tabGn); gz = bil(tabGz);
                                }
                                F = gc * gs;
                                cplx gFc[3];
                                for (int d = 0; d < 3; ++d) gFc[d] = (gn * nh[d] + gz * eta[d]) * gs - s_ / (b.len * b.len) * F * ch[d];
                                Fxi = gFc[0] * xi[0] + gFc[1] * xi[1] + gFc[2] * xi[2]; Fz = gFc[2];
                                goto haveF;
                            }
                            if (b.profile == "sheet") {
                                const double n = dot3(r, nh), e2 = dot3(r, eta);
                                const double sh = P.num(key("sigma_h"), 0.0);   // horizontal width (0: uniform)
                                const double ih = sh > 0 ? 1.0 / (sh * sh) : 0.0;
                                g = std::exp(-0.5 * n * n / (b.sigma * b.sigma) - 0.5 * e2 * e2 * ih);
                                for (int d = 0; d < 3; ++d) gd[d] = (-n / (b.sigma * b.sigma) * nh[d] - e2 * ih * eta[d]) * g;
                            } else {
                                const double rr = std::sqrt(dot3(rp, rp));
                                if (b.profile == "sech") {
                                    g = 1.0 / std::cosh(rr / sa); dg = -std::tanh(rr / sa) / sa * g;
                                } else if (b.profile == "supergauss") {
                                    const double q = rr / sb; g = std::exp(-0.5 * q * q * q * q); dg = -2.0 * q * q * q / sb * g;
                                } else {
                                    throw std::runtime_error("unknown beam profile " + b.profile);
                                }
                                if (rr > 1e-12) for (int d = 0; d < 3; ++d) gd[d] = dg * rp[d] / rr;
                            }
                            const double Fr = g * gs; F = Fr;
                            V3 gF; for (int d = 0; d < 3; ++d) gF[d] = gd[d] * gs - s_ / (b.len * b.len) * Fr * ch[d];
                            Fxi = dot3(gF, xi); Fz = gF[2];
                        }
                        haveF:
                        const V3 xr = {xg(i) - xc[0], yg(j) - xc[1], zg(zl) - xc[2]};
                        const cplx ph = b.UfT * std::exp(I * dot3(b.k, xr));
                        // a sin(phi) = Re[-i a exp(i phi)]
                        const cplx cxi = (-b.k[2] / kh * F + I * (Fz / kh - b.k[2] / (kh * kh) * Fxi)) * ph;
                        const size_t ix = pidx(zl, j, i);
                        b.C[0][ix] = cxi * xi[0]; b.C[1][ix] = cxi * xi[1];
                        b.C[2][ix] = F * ph;      b.C[3][ix] = -I * (N2 / b.omega) * F * ph;
                    }
        } else if (b.model == "polarized") {
            // body force with the free-wave polarization and a Gaussian envelope (width sigma
            // across the ray, length along it); steady envelope equation |Cg| dA/ds = F0 G
            b.F0 = b.amp * b.viscAmp * cgm / (std::sqrt(2.0 * M_PI) * b.len);
            const cplx pq[4] = {b.pol.u, b.pol.v, b.pol.w, b.pol.b};
            for (int zl = 0; zl < L.zc; ++zl)
                for (int j = 0; j < L.Ny; ++j)
                    for (int i = 0; i < L.Nx; ++i) {
                        V3 r = {xg(i) - b.xg[0], yg(j) - b.xg[1], zg(zl) - b.xg[2]};
                        r[0] -= L.Lx * std::round(r[0] / L.Lx);
                        r[1] -= L.Ly * std::round(r[1] / L.Ly);
                        const double s_ = dot3(r, ch), rp2 = dot3(r, r) - s_ * s_;
                        const double env = std::exp(-0.5 * rp2 / (b.sigma * b.sigma) - 0.5 * s_ * s_ / (b.len * b.len));
                        const V3 xr = {xg(i) - xc[0], yg(j) - xc[1], zg(zl) - xc[2]};
                        const cplx E = b.F0 * env * std::exp(I * dot3(b.k, xr));
                        for (int q = 0; q < 4; ++q) b.C[q][pidx(zl, j, i)] = pq[q] * E;
                    }
        } else {
            throw std::runtime_error("unknown wave-maker model " + b.model);
        }
        std::ostringstream s;
        s << "  beam " << ib << ": omega = " << b.omega << ", k = (" << b.k[0] << ", " << b.k[1] << ", " << b.k[2]
          << "), Cg = (" << b.cg[0] << ", " << b.cg[1] << ", " << b.cg[2] << "), generator at ("
          << b.xg[0] << ", " << b.xg[1] << ", " << b.xg[2] << "), w amplitude " << b.amp << ", " << b.model
          << (b.model == "pedal" ? ", Uf = " + std::to_string(b.UfT * 2 * M_PI / b.omega) + ", projection " + std::to_string(b.proj) : std::string())
          << ", viscous compensation x" << b.viscAmp
          << (b.focus ? ", focused at the collision point (pedal factor " + std::to_string(std::abs(b.focusFactor)) + " e^i" + std::to_string(std::arg(b.focusFactor)) + ")" : std::string());
        beams.push_back(std::move(b));
        if (L.rank == 0) { std::cout << s.str() << std::endl; }
    }
}

void Solver::setupHarmonics() {
    H.omega = P.list("harmonic_omegas");
    if (H.omega.empty()) return;
    H.t1 = P.num("harmonic_t1"); H.t2 = P.num("harmonic_t2");
    // harmonic_reduced = 1: keep u, v, w, p at the first two (mother-wave) frequencies and only
    // w, p at the others (secondary waves), which saves memory and disk on large grids
    const bool red = P.integer("harmonic_reduced", 0) != 0;
    H.keep.assign(H.omega.size() * 5, true);
    if (red)
        for (size_t fq = 0; fq < H.omega.size(); ++fq)
            for (int fld = 0; fld < 5; ++fld)
                H.keep[fq * 5 + fld] = fq < 2 ? fld != 3 : (fld == 2 || fld == 4);
    H.acc.resize(H.omega.size() * 5);
    for (size_t i = 0; i < H.acc.size(); ++i)
        if (H.keep[i]) H.acc[i].assign(L.nphys(), 0.0);
}

void Solver::setupSegments() {
    if (!P.has("segment_omega")) return;
    S.omega = P.num("segment_omega"); S.T = P.num("segment_length"); S.stride = P.num("segment_stride", S.T / 4);
    S.t1 = P.num("segment_t1", 0.0); S.t2 = P.num("segment_t2", 1e300);
    const std::string fl = P.str("segment_fields", "w,p");
    const std::string all = "uvwbp";
    for (char c : fl) { const size_t k = all.find(c); if (k != std::string::npos) S.fields.push_back(int(k)); }
    S.nslot = int(std::ceil(S.T / S.stride)) + 1;
    S.win.assign(S.nslot, -1); S.wsum.assign(S.nslot, 0.0);
    S.acc.assign(S.nslot, vector<vector<cplx>>(S.fields.size(), vector<cplx>(L.nphys(), 0.0)));
}

// called once per step with phys[] = u, v, w, b and pphys = p at time t
void Solver::accumulateSegments() {
    if (S.fields.empty()) return;
    const char* nm[5] = {"u", "v", "w", "b", "p"};
    // finalize windows that have ended
    for (int sl = 0; sl < S.nslot; ++sl) {
        const long k = S.win[sl];
        if (k < 0) continue;
        const double t0 = S.t1 + k * S.stride;
        if (t > t0 + S.T + 0.5 * dt) {
            for (size_t fi = 0; fi < S.fields.size(); ++fi) {
                char fn[64]; std::snprintf(fn, sizeof fn, "seg_%s_%03ld.c64", nm[S.fields[fi]], k);
                writeComplex3Df(S.acc[sl][fi], S.wsum[sl] > 0 ? 2.0 / S.wsum[sl] : 0.0, fn);
                std::fill(S.acc[sl][fi].begin(), S.acc[sl][fi].end(), cplx(0.0));
            }
            if (L.rank == 0) { std::ofstream o(out + "/segments.txt", std::ios::app); o << k << " " << t0 << " " << t0 + S.T << " " << S.omega << "\n"; }
            S.win[sl] = -1; S.wsum[sl] = 0.0;
        }
    }
    if (t < S.t1 || t > S.t2) return;
    const long kmax = long(std::floor((t - S.t1) / S.stride + 1e-9));
    const long kmin = std::max(0L, long(std::ceil((t - S.t1 - S.T) / S.stride - 1e-9)));
    for (long k = kmin; k <= kmax; ++k) {
        const double t0 = S.t1 + k * S.stride;
        if (t0 + S.T > S.t2 + 1e-9) continue;        // only complete windows
        const int sl = int(k % S.nslot);
        if (S.win[sl] != k) { if (S.win[sl] >= 0) continue; S.win[sl] = k; }
        const double wgt = std::pow(std::sin(M_PI * (t - t0) / S.T), 2) * dt;
        S.wsum[sl] += wgt;
        const cplx e = wgt * std::exp(I * S.omega * t);
        for (size_t fi = 0; fi < S.fields.size(); ++fi) {
            const int fld = S.fields[fi];
            const vector<double>& src = fld < 4 ? phys[fld] : pphys;
            vector<cplx>& a = S.acc[sl][fi];
            for (size_t i = 0; i < L.nphys(); ++i) a[i] += e * src[i];
        }
    }
}

// exact standing inertia-gravity mode between the walls (used for validation):
// w = A sin(m (z + Lz/2)) cos(kx x + ky y - omega t) exp(-nu |k|^2 t)
void Solver::exactMode(double time, int field, vector<double>& o) {
    const double decay = std::exp(-nu * (modeKx * modeKx + modeKy * modeKy + modeM * modeM) * time);
    WavePolarization pp_[2];
    const double sg[2] = {1.0, -1.0};
    for (int s = 0; s < 2; ++s) pp_[s] = igwPolarization({modeKx, modeKy, sg[s] * modeM}, modeOm, f, N2);
    for (int zl = 0; zl < L.zc; ++zl)
        for (int j = 0; j < L.Ny; ++j)
            for (int i = 0; i < L.Nx; ++i) {
                const double th = modeKx * xg(i) + modeKy * yg(j) - modeOm * time, zp = zg(zl) + 0.5 * Lz;
                cplx v = 0.0;
                for (int s = 0; s < 2; ++s) {
                    const cplx a = sg[s] * modeA / (2.0 * I) * std::exp(I * (sg[s] * modeM * zp + th));
                    const WavePolarization& w = pp_[s];
                    const cplx c = field == 0 ? w.u : field == 1 ? w.v : field == 2 ? w.w : field == 3 ? w.b : w.p;
                    v += a * c;
                }
                o[pidx(zl, j, i)] = v.real() * decay;
            }
}

void Solver::initialCondition() {
    modeTest = P.integer("mode_test", 0) != 0;
    if (!modeTest) return;
    modeA = P.num("mode_amp", 1e-3);
    modeKx = 2 * M_PI * P.num("mode_nx", 1) / L.Lx;
    modeKy = 2 * M_PI * P.num("mode_ny", 0) / L.Ly;
    modeM = M_PI * P.num("mode_nz", 1) / Lz;
    modeOm = igwFrequency({modeKx, modeKy, modeM}, f, N2);
    for (int k = 0; k < 4; ++k) {
        exactMode(0.0, k, phys[k]);
        L.forward(phys[k].data(), q[0][k].data());
        mask(q[0][k]);
    }
    if (P.integer("mode_exact_history", 0) && linear) {
        // exact past levels t = -dt, -2 dt, so that the third-order scheme is used from the start
        for (int lv = 1; lv <= 2; ++lv) {
            for (int k = 0; k < 4; ++k) {
                exactMode(-lv * dt, k, phys[k]);
                L.forward(phys[k].data(), q[lv][k].data());
                mask(q[lv][k]);
            }
            const size_t ns = L.nspec();
            for (size_t ix = 0; ix < ns; ++ix) {
                Nh[lv][0][ix] = f * q[lv][1][ix];  Nh[lv][1][ix] = -f * q[lv][0][ix];
                Nh[lv][2][ix] = q[lv][3][ix];      Nh[lv][3][ix] = -N2 * q[lv][2][ix];
            }
        }
        startLevels = 2;
    }
    std::ostringstream s; s << "  mode test: omega = " << modeOm << ", period = " << 2 * M_PI / modeOm;
    say(s.str());
}

void Solver::stepOnce() {
    const size_t ns = L.nspec(), nc = L.ncol();
    const int ord = std::min<long>(order, step + 1 + startLevels);
    double g0, a[3] = {0, 0, 0}, b[3] = {0, 0, 0};
    if (ord == 1) { g0 = 1.0; a[0] = 1.0; b[0] = 1.0; }
    else if (ord == 2) { g0 = 1.5; a[0] = 2.0; a[1] = -0.5; b[0] = 2.0; b[1] = -1.0; }
    else { g0 = 11.0 / 6.0; a[0] = 3.0; a[1] = -1.5; a[2] = 1.0 / 3.0; b[0] = 3.0; b[1] = -3.0; b[2] = 1.0; }

    // ---- 1. physical fields at t_n
    for (int k = 0; k < 4; ++k) L.backward(q[0][k].data(), phys[k].data());

    // ---- 2. harmonic accumulation (Hann window), using p from the previous step (time t_n)
    if (!H.omega.empty() && t >= H.t1 && t <= H.t2) {
        L.backward(p.data(), pphys.data());
        const double wgt = std::pow(std::sin(M_PI * (t - H.t1) / (H.t2 - H.t1)), 2) * dt;
        H.wsum += wgt;
        for (size_t fq = 0; fq < H.omega.size(); ++fq) {
            const cplx e = wgt * std::exp(I * H.omega[fq] * t);
            for (int fld = 0; fld < 5; ++fld) {
                const vector<double>& src = fld < 4 ? phys[fld] : pphys;
                if (!H.keep[fq * 5 + fld]) continue;
                vector<cplx>& acc = H.acc[fq * 5 + fld];
                for (size_t i = 0; i < L.nphys(); ++i) acc[i] += e * src[i];
            }
        }
    }

    // ---- 2b. time-resolved harmonics in successive windows (segment_omega)
    if (!S.fields.empty()) { L.backward(p.data(), pphys.data()); accumulateSegments(); }

    // ---- 3. products u_i q and explicit source terms in physical space
    const double* u = phys[0].data(); const double* v = phys[1].data();
    const double* w = phys[2].data(); const double* bb = phys[3].data();
    const size_t np = L.nphys();
    if (!linear)
        for (size_t i = 0; i < np; ++i) {
            pp[0][i] = u[i] * u[i]; pp[1][i] = u[i] * v[i]; pp[2][i] = u[i] * w[i];
            pp[3][i] = v[i] * v[i]; pp[4][i] = v[i] * w[i]; pp[5][i] = w[i] * w[i];
            pp[6][i] = u[i] * bb[i]; pp[7][i] = v[i] * bb[i]; pp[8][i] = w[i] * bb[i];
        }
    for (int k = 0; k < 4; ++k) {
        double* s = pp[9 + k].data(); const double* qq = phys[k].data();
        for (size_t i = 0; i < np; ++i) s[i] = -sponge[i] * qq[i];
    }
    for (const Beam& bm : beams) {
        const double R = ramp(bm);
        const cplx ph = std::exp(-I * bm.omega * t) * R;
        for (int k = 0; k < 4; ++k) {
            double* s = pp[9 + k].data(); const cplx* C = bm.C[k].data();
            for (size_t i = 0; i < np; ++i) s[i] += (C[i] * ph).real();
        }
    }
    const int first = linear ? 9 : 0;
    for (int k = first; k < 13; ++k) { L.forward(pp[k].data(), prod[k].data()); mask(prod[k]); }

    // ---- 4. explicit right-hand sides N(q^n)
    vector<cplx>* Nn = Nh[0];
    for (int k = 0; k < 4; ++k) Nn[k] = prod[9 + k];
    for (int z = 0; z <= Nz; ++z)
        for (size_t c = 0; c < nc; ++c) {
            const size_t ix = size_t(z) * nc + c;
            Nn[0][ix] += f * q[0][1][ix];
            Nn[1][ix] += -f * q[0][0][ix];
            Nn[2][ix] += q[0][3][ix];
            Nn[3][ix] += -N2 * q[0][2][ix];
        }
    if (!linear) {
        // u.grad q = div(u q):  x and y derivatives spectrally, z derivative by Chebyshev
        const int iz[4] = {2, 4, 5, 8};                    // uw, vw, ww, wb
        const int ix_[4] = {0, 1, 2, 6}, iy_[4] = {1, 3, 4, 7};
        for (int k = 0; k < 4; ++k) {
            dz(prod[iz[k]].data(), tmp.data());
            for (int z = 0; z <= Nz; ++z)
                for (size_t c = 0; c < nc; ++c) {
                    const size_t ix = size_t(z) * nc + c;
                    Nn[k][ix] -= I * L.kxc[c] * prod[ix_[k]][ix] + I * L.kyc[c] * prod[iy_[k]][ix] + tmp[ix];
                }
        }
    }

    // ---- 5. fractional step (1), explicit advective step:  qhat = sum a_j q^{n-j} + dt sum b_j N^{n-j}
    for (int k = 0; k < 4; ++k)
        for (size_t ix = 0; ix < ns; ++ix) {
            cplx s = 0.0;
            for (int j = 0; j < ord; ++j) s += a[j] * q[j][k][ix] + dt * b[j] * Nh[j][k][ix];
            hat[k][ix] = s;
        }

    // filter the predictor before the projection, so that the projected field stays solenoidal
    if (useFilter)
        for (int k = 0; k < 4; ++k) { gemm(Fz, hat[k].data(), tmp.data()); hat[k].swap(tmp); }

    // ---- 6. fractional step (2), pressure: lap p = div(uhat)/dt with dp/dz = extrapolated N_w
    //         at the walls (rotational form: the viscous part vanishes for flat free-slip walls),
    //         uhat2 = uhat - dt grad p
    dz(hat[2].data(), tmp.data());
    for (int z = 0; z <= Nz; ++z)
        for (size_t c = 0; c < nc; ++c) {
            const size_t ix = size_t(z) * nc + c;
            tmp[ix] = (I * L.kxc[c] * hat[0][ix] + I * L.kyc[c] * hat[1][ix] + tmp[ix]) / dt;
        }
    for (size_t c = 0; c < nc; ++c) {
        cplx gt = 0.0, gb = 0.0;
        for (int j = 0; j < ord; ++j) { gt += b[j] * Nh[j][2][c]; gb += b[j] * Nh[j][2][size_t(Nz) * nc + c]; }
        tmp[c] -= opN.tau * gt;                          // top: outward derivative = +dp/dz
        tmp[size_t(Nz) * nc + c] -= opN.tau * (-gb);     // bottom: outward derivative = -dp/dz
    }
    solve(opN, 0.0, tmp.data(), p.data());
    dz(p.data(), tmp.data());
    for (int z = 0; z <= Nz; ++z)
        for (size_t c = 0; c < nc; ++c) {
            const size_t ix = size_t(z) * nc + c;
            hat[0][ix] -= dt * I * L.kxc[c] * p[ix];
            hat[1][ix] -= dt * I * L.kyc[c] * p[ix];
            hat[2][ix] -= dt * tmp[ix];
        }

    // ---- 7. fractional step (3), viscous/diffusive Helmholtz equation (Diamantopoulos et al. 2021, Eq. 5):
    //         -alpha lap q^{n+1} + q^{n+1} = f,  alpha = nu dt/g0,  f = qhat2/g0,
    //         i.e. (D2 - k^2 - 1/alpha) q = -f/alpha in each Fourier column
    for (int k = 0; k < 4; ++k) {                      // rotate histories first
        std::swap(q[2][k], q[1][k]); std::swap(q[1][k], q[0][k]);   // q[0] now holds q^{n-2} (scratch)
        std::swap(Nh[2][k], Nh[1][k]); std::swap(Nh[1][k], Nh[0][k]);
    }
    for (int k = 0; k < 4; ++k) {
        const double diff = k < 3 ? nu : kap;
        const double alpha = diff * dt / g0;
        for (size_t ix = 0; ix < ns; ++ix) hat[k][ix] *= -1.0 / (g0 * alpha);    // -f/alpha
        const PenaltyOperator& op = (k == 0 || k == 1) ? opN : opD;   // u,v Neumann; w,b Dirichlet
        solve(op, 1.0 / alpha, hat[k].data(), q[0][k].data());
        mask(q[0][k]);
    }
    t += dt; ++step;
}

void Solver::diagnostics() {
    // energy, divergence, wall w, max |u|
    vector<double>* ph = phys;
    for (int k = 0; k < 4; ++k) L.backward(q[0][k].data(), ph[k].data());
    const size_t nc = L.ncol();
    dz(q[0][2].data(), tmp.data());
    for (int z = 0; z <= Nz; ++z)
        for (size_t c = 0; c < nc; ++c) {
            const size_t ix = size_t(z) * nc + c;
            tmp[ix] += I * L.kxc[c] * q[0][0][ix] + I * L.kyc[c] * q[0][1][ix];
        }
    L.backward(tmp.data(), pphys.data());
    double E = 0, dv = 0, umax = 0, wwall = 0;
    const double dA = L.Lx * L.Ly / (double(L.Nx) * L.Ny);
    for (int zl = 0; zl < L.zc; ++zl) {
        const int zgI = L.z0 + zl;
        for (int j = 0; j < L.Ny; ++j)
            for (int i = 0; i < L.Nx; ++i) {
                const size_t ix = pidx(zl, j, i);
                const double uu = ph[0][ix], vv = ph[1][ix], ww = ph[2][ix], bb = ph[3][ix];
                E += 0.5 * (uu * uu + vv * vv + ww * ww + bb * bb / N2) * G.w[zgI] * dA;
                dv = std::max(dv, std::fabs(pphys[ix]));
                umax = std::max(umax, std::sqrt(uu * uu + vv * vv + ww * ww));
                if (zgI == 0 || zgI == Nz) wwall = std::max(wwall, std::fabs(ww));
            }
    }
    double loc[4] = {E, dv, umax, wwall}, glo[4];
    MPI_Allreduce(&loc[0], &glo[0], 1, MPI_DOUBLE, MPI_SUM, L.comm);
    MPI_Allreduce(&loc[1], &glo[1], 3, MPI_DOUBLE, MPI_MAX, L.comm);
    char buf[256];
    std::snprintf(buf, sizeof buf, "step %7ld  t = %9.3f  E = %.6e  max|div u| = %.2e  max|u| = %.3e  max|w|_wall = %.2e",
                  step, t, glo[0], glo[1], glo[2], glo[3]);
    say(buf);
    if (!std::isfinite(glo[0])) throw std::runtime_error("solution diverged");
    if (modeTest) {
        double err[4] = {0, 0, 0, 0}, ref[4] = {0, 0, 0, 0};
        for (int k = 0; k < 4; ++k) {
            exactMode(t, k, pp[0]);
            for (size_t i = 0; i < L.nphys(); ++i) {
                err[k] = std::max(err[k], std::fabs(ph[k][i] - pp[0][i]));
                ref[k] = std::max(ref[k], std::fabs(pp[0][i]));
            }
        }
        double ge[4], gr[4];
        MPI_Allreduce(err, ge, 4, MPI_DOUBLE, MPI_MAX, L.comm);
        MPI_Allreduce(ref, gr, 4, MPI_DOUBLE, MPI_MAX, L.comm);
        std::snprintf(buf, sizeof buf, "  mode test relative max error: u %.3e  v %.3e  w %.3e  b %.3e",
                      ge[0] / gr[0], gr[1] > 0 ? ge[1] / gr[1] : ge[1], ge[2] / gr[2], ge[3] / gr[3]);
        say(buf);
    }
}

void Solver::writeField3D(const vector<double>& a, const std::string& name, bool single) {
    MPI_File fh;
    const std::string fn = out + "/" + name;
    MPI_File_open(L.comm, fn.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
    MPI_File_set_size(fh, 0);
    const size_t n = L.nphys();
    const MPI_Offset off = MPI_Offset(L.z0) * L.Ny * L.Nx;
    if (single) {
        vector<float> s(a.begin(), a.begin() + n);
        MPI_File_write_at_all(fh, off * 4, s.data(), int(n), MPI_FLOAT, MPI_STATUS_IGNORE);
    } else {
        MPI_File_write_at_all(fh, off * 8, a.data(), int(n), MPI_DOUBLE, MPI_STATUS_IGNORE);
    }
    MPI_File_close(&fh);
}

void Solver::writeComplex3D(const vector<cplx>& a, const std::string& name) {
    MPI_File fh;
    const std::string fn = out + "/" + name;
    MPI_File_open(L.comm, fn.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
    MPI_File_set_size(fh, 0);
    const MPI_Offset off = MPI_Offset(L.z0) * L.Ny * L.Nx * 16;
    MPI_File_write_at_all(fh, off, a.data(), int(2 * L.nphys()), MPI_DOUBLE, MPI_STATUS_IGNORE);
    MPI_File_close(&fh);
}

void Solver::writeComplex3Df(const vector<cplx>& a, double scale, const std::string& name) {
    MPI_File fh;
    const std::string fn = out + "/" + name;
    MPI_File_open(L.comm, fn.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
    MPI_File_set_size(fh, 0);
    const size_t n = L.nphys();
    vector<float> b(2 * n);
    for (size_t i = 0; i < n; ++i) { b[2 * i] = float(a[i].real() * scale); b[2 * i + 1] = float(a[i].imag() * scale); }
    const MPI_Offset off = MPI_Offset(L.z0) * L.Ny * L.Nx * 8;
    MPI_File_write_at_all(fh, off, b.data(), int(2 * n), MPI_FLOAT, MPI_STATUS_IGNORE);
    MPI_File_close(&fh);
}

void Solver::writeMeta() {
    if (L.rank != 0) return;
    std::ofstream m(out + "/meta.json");
    m.precision(17);
    m << "{\n  \"Nx\": " << L.Nx << ", \"Ny\": " << L.Ny << ", \"Nz\": " << Nz
      << ", \"Lx\": " << L.Lx << ", \"Ly\": " << L.Ly << ", \"Lz\": " << Lz
      << ",\n  \"f\": " << f << ", \"N\": " << std::sqrt(N2) << ", \"nu\": " << nu << ", \"kappa\": " << kap
      << ", \"dt\": " << dt << ", \"z_basis\": \"" << G.name() << "\",\n  \"layout\": \"[z][y][x], x fastest; z from top (+Lz/2) to bottom\",\n  \"z\": [";
    for (int i = 0; i <= Nz; ++i) m << (i ? ", " : "") << G.z[i];
    m << "],\n  \"zweights\": [";
    for (int i = 0; i <= Nz; ++i) m << (i ? ", " : "") << G.w[i];
    m << "],\n  \"beams\": [";
    for (size_t ib = 0; ib < beams.size(); ++ib) {
        const Beam& b = beams[ib];
        m << (ib ? ",\n    " : "\n    ") << "{\"omega\": " << b.omega << ", \"k\": [" << b.k[0] << ", " << b.k[1] << ", "
          << b.k[2] << "], \"cg\": [" << b.cg[0] << ", " << b.cg[1] << ", " << b.cg[2] << "], \"xc\": [" << b.xc[0]
          << ", " << b.xc[1] << ", " << b.xc[2] << "], \"xg\": [" << b.xg[0] << ", " << b.xg[1] << ", " << b.xg[2]
          << "], \"profile\": \"" << b.profile << "\", \"sigma\": " << b.sigma << ", \"length\": " << b.len << ", \"amp\": " << b.amp << "}";
    }
    m << "],\n  \"harmonic_omegas\": [";
    for (size_t i = 0; i < H.omega.size(); ++i) m << (i ? ", " : "") << H.omega[i];
    m << "],\n  \"harmonic_window\": [" << H.t1 << ", " << H.t2 << "],\n  \"input\": {";
    bool firstK = true;
    for (auto& kv : P.all()) { m << (firstK ? "" : ", ") << "\"" << kv.first << "\": \"" << kv.second << "\""; firstK = false; }
    m << "}\n}\n";
}

void Solver::checkpoint(bool write) {
    const std::string fn = out + "/checkpoint_rank" + std::to_string(L.rank) + ".bin";
    if (write) {
        std::ofstream o(fn, std::ios::binary);
        o.write(reinterpret_cast<const char*>(&t), sizeof t);
        o.write(reinterpret_cast<const char*>(&step), sizeof step);
        for (int lv = 0; lv < 3; ++lv)
            for (int k = 0; k < 4; ++k) {
                o.write(reinterpret_cast<const char*>(q[lv][k].data()), q[lv][k].size() * sizeof(cplx));
                o.write(reinterpret_cast<const char*>(Nh[lv][k].data()), Nh[lv][k].size() * sizeof(cplx));
            }
        o.write(reinterpret_cast<const char*>(p.data()), p.size() * sizeof(cplx));
        // time-harmonic accumulators, so that a restart inside the averaging window is exact
        o.write(reinterpret_cast<const char*>(&H.wsum), sizeof H.wsum);
        for (auto& a : H.acc) if (!a.empty()) o.write(reinterpret_cast<const char*>(a.data()), a.size() * sizeof(cplx));
    } else {
        std::ifstream i(fn, std::ios::binary);
        if (!i) throw std::runtime_error("restart file not found: " + fn + " (restart needs the same number of ranks)");
        i.read(reinterpret_cast<char*>(&t), sizeof t);
        i.read(reinterpret_cast<char*>(&step), sizeof step);
        for (int lv = 0; lv < 3; ++lv)
            for (int k = 0; k < 4; ++k) {
                i.read(reinterpret_cast<char*>(q[lv][k].data()), q[lv][k].size() * sizeof(cplx));
                i.read(reinterpret_cast<char*>(Nh[lv][k].data()), Nh[lv][k].size() * sizeof(cplx));
            }
        i.read(reinterpret_cast<char*>(p.data()), p.size() * sizeof(cplx));
        if (i.read(reinterpret_cast<char*>(&H.wsum), sizeof H.wsum)) {
            for (auto& a : H.acc) { if (!a.empty()) i.read(reinterpret_cast<char*>(a.data()), a.size() * sizeof(cplx)); }
        } else {
            H.wsum = 0;
        }
        say("  restarted at t = " + std::to_string(t));
    }
}

void Solver::run() {
    if (P.integer("dump_forcing", 0)) {
        // diagnostic: write the complex wave-maker forcing C_q(x) of each beam, F_q = Re[C_q exp(-i omega t)]
        // once the ramp has saturated, in the layout of the harmonics (forcing_<beam>_<u|v|w|b>.c128),
        // for the control-volume energy balance of the whole field (post/controlVolumeTotal.m); no time steps
        const char* nm[4] = {"u", "v", "w", "b"};
        for (size_t ib = 0; ib < beams.size(); ++ib)
            for (int k = 0; k < 4; ++k) {
                char fn[64]; std::snprintf(fn, sizeof fn, "forcing_%d_%s.c128", int(ib), nm[k]);
                writeComplex3D(beams[ib].C[k], fn);
            }
        say("  wave-maker forcing written; no time steps (dump_forcing = 1)");
        return;
    }
    auto t0 = std::chrono::steady_clock::now();
    diagnostics();
    const long last = P.integer("restart", 0) ? nsteps : step + nsteps;   // after a restart: up to step nsteps in total
    while (step < last) {
        stepOnce();
        if (nlog > 0 && step % nlog == 0) {
            diagnostics();
            const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            char buf[128]; std::snprintf(buf, sizeof buf, "  wall time %.1f s (%.3f s/step)", el, el / (step));
            say(buf);
        }
        if (nsnap > 0 && step % nsnap == 0) {
            const char* nm[4] = {"u", "v", "w", "b"};
            for (int k = 0; k < 4; ++k) {
                L.backward(q[0][k].data(), phys[k].data());
                char fn[64]; std::snprintf(fn, sizeof fn, "snap_%s_%06ld.f32", nm[k], step);
                writeField3D(phys[k], fn, true);
            }
            if (L.rank == 0) { std::ofstream s(out + "/snapshots.txt", std::ios::app); s << step << " " << t << "\n"; }
        }
        if (nckpt > 0 && step % nckpt == 0) checkpoint(true);
    }
    if (nckpt > 0 && step % nckpt != 0) checkpoint(true);   // final state, before the harmonics are normalized
    if (!H.omega.empty() && H.wsum > 0) {
        const char* nm[5] = {"u", "v", "w", "b", "p"};
        for (size_t fq = 0; fq < H.omega.size(); ++fq)
            for (int fld = 0; fld < 5; ++fld) {
                if (!H.keep[fq * 5 + fld]) continue;
                vector<cplx>& a = H.acc[fq * 5 + fld];
                for (auto& x : a) x *= 2.0 / H.wsum;   // q = Re[Q exp(-i omega t)]
                char fn[64]; std::snprintf(fn, sizeof fn, "harm_%s_%d.c128", nm[fld], int(fq));
                writeComplex3D(a, fn);
            }
        say("  harmonics written for window [" + std::to_string(H.t1) + ", " + std::to_string(H.t2) + "]");
    }
    if (P.integer("final_fields", 1)) {
        const char* nm[4] = {"u", "v", "w", "b"};
        for (int k = 0; k < 4; ++k) {
            L.backward(q[0][k].data(), phys[k].data());
            writeField3D(phys[k], std::string("final_") + nm[k] + ".f64", false);
        }
        L.backward(p.data(), pphys.data());
        writeField3D(pphys, "final_p.f64", false);
    }
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rc = 0;
    try {
        if (argc < 2) throw std::runtime_error("usage: igwdns input.txt");
        Params prm(argv[1]);
        Solver s(prm, MPI_COMM_WORLD);
        s.run();
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << std::endl;
        rc = 1;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    return rc;
}
