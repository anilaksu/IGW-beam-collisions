#include "layout.hpp"
#include <cmath>
#include <cstring>
#include <stdexcept>

static void split(int n, int p, std::vector<int>& cnt, std::vector<int>& st) {
    cnt.assign(p, n / p); st.assign(p, 0);
    for (int r = 0; r < n % p; ++r) cnt[r]++;
    for (int r = 1; r < p; ++r) st[r] = st[r - 1] + cnt[r - 1];
}

void Layout::init(MPI_Comm c, int Nx_, int Ny_, int Nzp_, double Lx_, double Ly_) {
    comm = c; MPI_Comm_rank(comm, &rank); MPI_Comm_size(comm, &nproc);
    Nx = Nx_; Ny = Ny_; Nzp = Nzp_; Nkx = Nx / 2 + 1; Lx = Lx_; Ly = Ly_;
    if (Nx % 2 || Ny % 2) throw std::runtime_error("Nx and Ny must be even");
    if (nproc > Nzp || nproc > Nkx) throw std::runtime_error("too many MPI ranks for this grid");
    split(Nzp, nproc, zcount, zstart); split(Nkx, nproc, kcount, kstart);
    zc = zcount[rank]; z0 = zstart[rank]; kc = kcount[rank]; k0 = kstart[rank];
    kxv.resize(Nkx); kyv.resize(Ny);
    for (int i = 0; i < Nkx; ++i) kxv[i] = 2 * M_PI * i / Lx;
    for (int j = 0; j < Ny; ++j) {
        int js = j <= Ny / 2 ? j : j - Ny;
        if (j == Ny / 2) js = 0;                       // Nyquist: removed by the mask
        kyv[j] = 2 * M_PI * js / Ly;
    }
    k2.resize(ncol()); kxc.resize(ncol()); kyc.resize(ncol()); keep.resize(ncol());
    for (int i = 0; i < kc; ++i)
        for (int j = 0; j < Ny; ++j) {
            const int c = i * Ny + j, ig = k0 + i;
            int js = j <= Ny / 2 ? j : j - Ny;
            kxc[c] = kxv[ig]; kyc[c] = kyv[j];
            k2[c] = kxc[c] * kxc[c] + kyc[c] * kyc[c];
            keep[c] = (3 * ig <= Nx && 3 * std::abs(js) <= Ny && ig != Nx / 2 && j != Ny / 2) ? 1 : 0;
        }
    rbuf_.resize(std::max<size_t>(1, nphys()));
    pbuf_.resize(std::max<size_t>(1, nplane()));
    sbuf_.resize(std::max<size_t>(1, nplane()));
    tbuf_.resize(std::max<size_t>(1, nplane()));
    int n[2] = {Ny, Nx};
    if (zc > 0) {
        pf_ = fftw_plan_many_dft_r2c(2, n, zc, rbuf_.data(), nullptr, 1, Ny * Nx,
                                     reinterpret_cast<fftw_complex*>(pbuf_.data()), nullptr, 1, Ny * Nkx,
                                     FFTW_MEASURE);
        pb_ = fftw_plan_many_dft_c2r(2, n, zc, reinterpret_cast<fftw_complex*>(pbuf_.data()), nullptr, 1,
                                     Ny * Nkx, rbuf_.data(), nullptr, 1, Ny * Nx, FFTW_MEASURE);
    }
    // forward transpose: send to rank s the block [zl][kx in s][ky]; receive from r into
    // col rows z in r (contiguous).  Counts in doubles (2 per complex).
    scnt_f_.resize(nproc); sdsp_f_.resize(nproc); rcnt_f_.resize(nproc); rdsp_f_.resize(nproc);
    for (int s = 0; s < nproc; ++s) {
        scnt_f_[s] = 2 * zc * kcount[s] * Ny;
        rcnt_f_[s] = 2 * zcount[s] * kc * Ny;
    }
    sdsp_f_[0] = rdsp_f_[0] = 0;
    for (int s = 1; s < nproc; ++s) {
        sdsp_f_[s] = sdsp_f_[s - 1] + scnt_f_[s - 1];
        rdsp_f_[s] = rdsp_f_[s - 1] + rcnt_f_[s - 1];
    }
}

Layout::~Layout() {
    if (pf_) fftw_destroy_plan(pf_);
    if (pb_) fftw_destroy_plan(pb_);
}

void Layout::toColumns(const cplx* plane, cplx* col) {
    // pack: for each destination s, block ordered [zl][kxl_s][ky]
    size_t p = 0;
    for (int s = 0; s < nproc; ++s)
        for (int zl = 0; zl < zc; ++zl)
            for (int i = 0; i < kcount[s]; ++i) {
                const int ig = kstart[s] + i;
                for (int j = 0; j < Ny; ++j) sbuf_[p++] = plane[(size_t(zl) * Ny + j) * Nkx + ig];
            }
    MPI_Alltoallv(sbuf_.data(), scnt_f_.data(), sdsp_f_.data(), MPI_DOUBLE,
                  col, rcnt_f_.data(), rdsp_f_.data(), MPI_DOUBLE, comm);
}

void Layout::toPlanes(const cplx* col, cplx* plane) {
    // the forward receive layout is exactly the backward send layout (col rows by z-range)
    MPI_Alltoallv(const_cast<cplx*>(col), rcnt_f_.data(), rdsp_f_.data(), MPI_DOUBLE,
                  tbuf_.data(), scnt_f_.data(), sdsp_f_.data(), MPI_DOUBLE, comm);
    size_t p = 0;
    for (int s = 0; s < nproc; ++s)
        for (int zl = 0; zl < zc; ++zl)
            for (int i = 0; i < kcount[s]; ++i) {
                const int ig = kstart[s] + i;
                for (int j = 0; j < Ny; ++j) plane[(size_t(zl) * Ny + j) * Nkx + ig] = tbuf_[p++];
            }
}

void Layout::forward(const double* phys, cplx* col) {
    if (zc > 0) {
        std::memcpy(rbuf_.data(), phys, sizeof(double) * nphys());
        fftw_execute(pf_);
        const double s = 1.0 / (double(Nx) * Ny);
        for (size_t i = 0; i < nplane(); ++i) pbuf_[i] *= s;
    }
    toColumns(pbuf_.data(), col);
}

void Layout::backward(const cplx* col, double* phys) {
    toPlanes(col, pbuf_.data());
    if (zc > 0) {
        fftw_execute(pb_);       // c2r destroys pbuf_, which is scratch anyway
        std::memcpy(phys, rbuf_.data(), sizeof(double) * nphys());
    }
}
