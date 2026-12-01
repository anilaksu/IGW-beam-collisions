# IGW-beam-collisions

Codes for the paper

> A. A. Aksu and Y. Kutluk, *Nonlinear generation of secondary waves by three-dimensional collisions of inertia-gravity wave beams in a rotating stratified fluid*, submitted to Physics of Fluids.

The repository contains the analytical solution and figure scripts (MATLAB) and the parallel three-dimensional solver used for the viscous simulations of the paper (C++/MPI), together with the input files of every simulated case and the post-processing scripts.

## Contents

| Folder | Contents |
|---|---|
| `MATLAB Codes/` | `main.m` reproduces all figures and numerical values of the theory: collision forcing, Cauchy-integral solution for all field variables with rotation, directions, phases and energy transfer of the secondary beams, conical waves, cut-off frequencies, and the comparison with the simulations. `functions/` holds the functions it calls, `dnsdata/` the post-processed simulation results, and `world_rotation_figure.py` draws Fig. 1. |
| `DNS Solver/` | `src/` and `Makefile`: Fourier–Legendre spectral solver of the rotating Boussinesq equations with virtual wave makers (see `DNS Solver/README.md`). `cases/`: input files of the simulations of Tables II, III and V. `post/`: MATLAB post-processing (harmonic analysis, radial-basis-function interpolation, energy fluxes, phases and control-volume balances). `results/`: validation and summary outputs. |
| `figs/` | Output folder of the figures. |

The folder names and their relative positions are used by the scripts; keep them unchanged.

## Requirements

- MATLAB R2015a or later (or GNU Octave for most scripts).
- Python 3 with NumPy, Matplotlib and Basemap for Fig. 1.
- For the solver: an MPI C++17 compiler, FFTW3, BLAS and LAPACK.

## Usage

```matlab
cd "MATLAB Codes"
main          % writes figs/*.jpg and main_log.txt with all values quoted in the paper
```

```bash
cd "DNS Solver"
make
mpirun -np 16 ./igwdns cases/collision_phi90.txt   # one simulated collision
```

Then run `DNS Solver/post/dnsPost.m` (and `dnsPostWide.m`) to update `MATLAB Codes/dnsdata`.

## Citation

If you use these codes, please cite the paper above.

## License

MIT License, see `LICENSE`.
