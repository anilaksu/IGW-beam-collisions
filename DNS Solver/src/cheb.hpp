// cheb.hpp -- Gauss-Lobatto collocation in z (Chebyshev or Legendre nodes), with
// boundary conditions imposed weakly by a penalty term (Hesthaven 2000).
//
// The penalized second-derivative operator A = D2 - tau*Q*B is diagonalized once,
// A = V diag(lam) V^{-1}, so that every Helmholtz/Poisson problem
//     (A - mu I) u = r - tau*Q*g
// for any horizontal wavenumber (any mu >= 0) is solved by two matrix products.
#pragma once
#include <string>
#include <vector>

enum class Basis { Chebyshev, Legendre };

struct ChebGrid {
    Basis basis = Basis::Chebyshev;
    int N = 0;                 // polynomial degree (N+1 nodes, index 0 = top)
    double Lz = 1.0;           // domain height, z in [-Lz/2, Lz/2]
    std::vector<double> x;     // reference nodes in [-1, 1] (x[0] = +1)
    std::vector<double> z;     // node positions (z[0] = +Lz/2, z[N] = -Lz/2)
    std::vector<double> w;     // quadrature weights (Clenshaw-Curtis or Gauss-Lobatto-Legendre)
    std::vector<double> D;     // first-derivative matrix (row-major, (N+1)^2)
    std::vector<double> D2;    // second-derivative matrix
    void build(int N, double Lz, Basis basis);
    std::string name() const { return basis == Basis::Chebyshev ? "Chebyshev-Gauss-Lobatto" : "Legendre-Gauss-Lobatto"; }
};

enum class BC { Dirichlet, Neumann };

// Diagonalized penalized operator for one boundary-condition type.
struct PenaltyOperator {
    BC bc;
    double tau = 0, c = 1;     // penalty strength and its scaling constant
    std::vector<double> V, Vinv, lam;   // A = V diag(lam) V^-1 (row-major)
    int nullIndex = -1;        // index of the zero eigenvalue (Neumann only)
    // c: requested constant; if the penalized spectrum is not real, nearby values
    // of c are tried (the scheme is consistent for any c above the stability bound)
    void build(const ChebGrid& g, BC bc, double c = 1.0);
};

// Exponential filter on the modal (Chebyshev or Legendre) coefficients, returned as a
// nodal matrix F = V diag(s) V^{-1}.
std::vector<double> chebFilterMatrix(const ChebGrid& g, double alpha, int order, double cutoff);
