// layout.hpp -- slab domain decomposition and the parallel transform.
//
// Physical space : real    phys[zl][y][x]   (z-planes distributed over ranks)
// Plane spectra  : complex plane[zl][ky][kx] (after 2-D real FFT of each plane)
// Column space   : complex col[z][kxl][ky]  (kx distributed, full z columns)
//
// The plane <-> column exchange is a global transpose done with MPI_Alltoallv,
// as in Karniadakis & Kirby (2003), ch. 10. In column space every (kx,ky) pair owns
// a complete Chebyshev column, so all z operations are local matrix products.
#pragma once
#include <complex>
#include <vector>
#include <mpi.h>
#include <fftw3.h>

using cplx = std::complex<double>;

struct Layout {
    MPI_Comm comm;
    int rank = 0, nproc = 1;
    int Nx, Ny, Nzp, Nkx;                 // Nzp = Nz+1 Chebyshev nodes, Nkx = Nx/2+1
    double Lx, Ly;
    std::vector<int> zcount, zstart, kcount, kstart;
    int zc, z0, kc, k0;                   // this rank's z-planes and kx-lines
    std::vector<double> kxv, kyv;         // wavenumbers (global kx, all ky)
    std::vector<double> k2;               // kx^2+ky^2 for local columns, index c = kxl*Ny+ky
    std::vector<double> kxc, kyc;         // kx, ky for local columns
    std::vector<unsigned char> keep;      // 2/3-rule dealiasing mask for local columns
    size_t nphys() const { return size_t(zc) * Ny * Nx; }
    size_t nplane() const { return size_t(zc) * Ny * Nkx; }
    size_t ncol() const { return size_t(kc) * Ny; }          // columns on this rank
    size_t nspec() const { return size_t(Nzp) * ncol(); }

    void init(MPI_Comm c, int Nx, int Ny, int Nzp, double Lx, double Ly);
    // physical (real) -> column spectral (complex), normalized Fourier coefficients
    void forward(const double* phys, cplx* col);
    // column spectral -> physical
    void backward(const cplx* col, double* phys);
    ~Layout();
private:
    fftw_plan pf_ = nullptr, pb_ = nullptr;
    std::vector<double> rbuf_;
    std::vector<cplx> pbuf_, sbuf_, tbuf_;
    std::vector<int> scnt_f_, sdsp_f_, rcnt_f_, rdsp_f_;   // counts in units of double
    void toColumns(const cplx* plane, cplx* col);
    void toPlanes(const cplx* col, cplx* plane);
};
