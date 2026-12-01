#include "cheb.hpp"
#include <cmath>
#include <stdexcept>
#include <algorithm>

extern "C" {
void dgeev_(const char* jobvl, const char* jobvr, const int* n, double* a, const int* lda,
            double* wr, double* wi, double* vl, const int* ldvl, double* vr, const int* ldvr,
            double* work, const int* lwork, int* info);
void dgetrf_(const int* m, const int* n, double* a, const int* lda, int* ipiv, int* info);
void dgetri_(const int* n, double* a, const int* lda, const int* ipiv, double* work,
             const int* lwork, int* info);
}

// Legendre polynomial P_n(x) and its derivative
static void legendre(int n, double x, double& p, double& dp) {
    double p0 = 1.0, p1 = x;
    if (n == 0) { p = 1.0; dp = 0.0; return; }
    for (int k = 2; k <= n; ++k) { const double p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
    p = p1;
    dp = (std::fabs(x) < 1.0) ? n * (x * p1 - p0) / (x * x - 1.0) : 0.5 * n * (n + 1) * std::pow(x, n + 1);
}

void ChebGrid::build(int N_, double Lz_, Basis basis_) {
    N = N_; Lz = Lz_; basis = basis_;
    const int n = N + 1;
    x.resize(n);
    if (basis == Basis::Chebyshev) {
        for (int j = 0; j < n; ++j) x[j] = std::cos(M_PI * j / N);
    } else {
        // Gauss-Lobatto-Legendre nodes: +-1 and the roots of P_N', by Newton iteration on
        // (1 - x^2) P_N'(x) starting from the Chebyshev nodes
        for (int j = 0; j < n; ++j) {
            double xx = std::cos(M_PI * j / N);
            if (j == 0 || j == N) { x[j] = xx; continue; }
            for (int it = 0; it < 100; ++it) {           // x P_N - P_{N-1} ~ (1 - x^2) P_N'
                double p, dp, pm, dpm; legendre(N, xx, p, dp); legendre(N - 1, xx, pm, dpm);
                const double dx = (xx * p - pm) / ((N + 1) * p);
                xx -= dx;
                if (std::fabs(dx) < 1e-16) break;
            }
            x[j] = xx;
        }
    }
    // differentiation matrix from barycentric weights (valid for any node set)
    std::vector<double> lw(n, 1.0);
    for (int j = 0; j < n; ++j) {
        double s = 1.0;
        for (int k = 0; k < n; ++k) if (k != j) s *= 2.0 * (x[j] - x[k]);   // scaled to avoid underflow
        lw[j] = 1.0 / s;
    }
    D.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        double s = 0;
        for (int j = 0; j < n; ++j) if (i != j) {
            D[i * n + j] = (lw[j] / lw[i]) / (x[i] - x[j]);
            s += D[i * n + j];
        }
        D[i * n + i] = -s;                       // negative-sum trick
    }
    const double sc = 2.0 / Lz;
    for (auto& d : D) d *= sc;
    D2.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k) {
            const double a = D[i * n + k];
            for (int j = 0; j < n; ++j) D2[i * n + j] += a * D[k * n + j];
        }
    z.resize(n);
    for (int j = 0; j < n; ++j) z[j] = 0.5 * Lz * x[j];
    w.assign(n, 0.0);
    if (basis == Basis::Chebyshev) {                 // Clenshaw-Curtis weights
        for (int j = 0; j < n; ++j) {
            double theta = M_PI * j / N, s = 0;
            for (int k = 1; k <= N / 2; ++k) {
                double b = (k == N / 2 && N % 2 == 0) ? 1.0 : 2.0;
                s += b * std::cos(2 * k * theta) / (4.0 * k * k - 1.0);
            }
            double cj = (j == 0 || j == N) ? 1.0 : 2.0;
            w[j] = cj / N * (1.0 - s) * 0.5 * Lz;
        }
    } else {                                          // Gauss-Lobatto-Legendre weights
        for (int j = 0; j < n; ++j) {
            double p, dp; legendre(N, x[j], p, dp);
            w[j] = 2.0 / (N * (N + 1.0) * p * p) * 0.5 * Lz;
        }
    }
}

static void invertMatrix(std::vector<double>& A, int n) {
    // row-major data are the transpose for LAPACK; inv(A^T) = inv(A)^T, so the
    // row-major result is inv(A)
    std::vector<int> ipiv(n); int info;
    dgetrf_(&n, &n, A.data(), &n, ipiv.data(), &info);
    if (info) throw std::runtime_error("dgetrf failed");
    int lwork = 64 * n; std::vector<double> work(lwork);
    dgetri_(&n, A.data(), &n, ipiv.data(), work.data(), &lwork, &info);
    if (info) throw std::runtime_error("dgetri failed");
}

void PenaltyOperator::build(const ChebGrid& g, BC bc_, double c0) {
    bc = bc_;
    const int N = g.N, n = N + 1;
    const double h = 0.5 * g.Lz / (double(N) * N);   // smallest node spacing scale
    const double tries[] = {1.0, 0.5, 0.75, 1.5, 2.0, 0.35, 3.0};
    for (double f : tries) {
        c = c0 * f;
        tau = (bc == BC::Dirichlet) ? c / (h * h) : c / h;
        std::vector<double> A = g.D2;
        for (int side = 0; side < 2; ++side) {
            const int j = side == 0 ? 0 : N;               // node 0 = top, node N = bottom
            const double nrm = side == 0 ? 1.0 : -1.0;     // outward normal
            for (int k = 0; k < n; ++k) {
                double B = (bc == BC::Dirichlet) ? (k == j ? 1.0 : 0.0) : nrm * g.D[j * n + k];
                A[j * n + k] -= tau * B;
            }
        }
        // LAPACK is column-major: the transposed copy At is A in column-major order,
        // so dgeev returns the right eigenvectors of A.
        std::vector<double> At(n * n);
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) At[j * n + i] = A[i * n + j];
        std::vector<double> wr(n), wi(n), vr(n * n), work(8 * n);
        int lwork = 8 * n, info, one = 1; double dummy;
        dgeev_("N", "V", &n, At.data(), &n, wr.data(), wi.data(), &dummy, &one, vr.data(), &n,
               work.data(), &lwork, &info);
        if (info) throw std::runtime_error("dgeev failed");
        double imax = 0, rmax = 0;
        for (int i = 0; i < n; ++i) { imax = std::max(imax, std::fabs(wi[i])); rmax = std::max(rmax, std::fabs(wr[i])); }
        if (imax > 1e-12 * rmax) continue;            // complex pair: try another penalty constant
        lam = wr;
        V.assign(n * n, 0.0);                         // vr column-major: vr[i + k*n] = V(i,k)
        for (int i = 0; i < n; ++i) for (int k = 0; k < n; ++k) V[i * n + k] = vr[i + k * n];
        Vinv = V; invertMatrix(Vinv, n);
        nullIndex = -1;
        if (bc == BC::Neumann) {
            int im = 0;
            for (int i = 1; i < n; ++i) if (std::fabs(lam[i]) < std::fabs(lam[im])) im = i;
            if (std::fabs(lam[im]) < 1e-7 * rmax) nullIndex = im;
        }
        return;
    }
    throw std::runtime_error("no penalty constant gave a real spectrum; change penalty_dirichlet/penalty_neumann");
}

std::vector<double> chebFilterMatrix(const ChebGrid& g, double alpha, int order, double cutoff) {
    const int N = g.N, n = N + 1;
    // modal Vandermonde matrix Vm(i,k) = phi_k(x_i), phi = Chebyshev T_k or Legendre P_k
    std::vector<double> Vm(n * n), Vi;
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k) {
            if (g.basis == Basis::Chebyshev) Vm[i * n + k] = std::cos(k * std::acos(std::max(-1.0, std::min(1.0, g.x[i]))));
            else { double p, dp; legendre(k, g.x[i], p, dp); Vm[i * n + k] = p; }
        }
    Vi = Vm; invertMatrix(Vi, n);
    std::vector<double> s(n), F(n * n, 0.0);
    for (int k = 0; k < n; ++k) {
        double eta = double(k) / N;
        s[k] = eta <= cutoff ? 1.0 : std::exp(-alpha * std::pow((eta - cutoff) / (1.0 - cutoff), order));
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double a = 0;
            for (int k = 0; k < n; ++k) a += Vm[i * n + k] * s[k] * Vi[k * n + j];
            F[i * n + j] = a;
        }
    return F;
}
