# IGWBeamDNS — parallel 3-D solver for colliding inertia-gravity wave beams

IGWBeamDNS solves the fully nonlinear, rotating Boussinesq equations of the manuscript
(Eqs. 1–5, with viscosity and diffusion added) in three dimensions. Two or more virtual
wave makers generate tube beams (Gaussian, sech or super-Gaussian profile) that collide, so
that the secondary waves can be compared with the Cauchy-integral theory.

```
du/dt + u.grad u + f z x u = -grad p + b z + nu lap u + F_u - s(x) u
db/dt + u.grad b + N^2 w   = kappa lap b + F_b - s(x) b,        div u = 0
```

- `b = -g rho/rho0` is the buoyancy perturbation.
- `s(x)` is a sponge layer (Rayleigh damping) along the six sides of the domain.
- `F` is the wave-maker forcing.

## Numerical method

| Part | Choice | Source used |
|---|---|---|
| x, y | Fourier pseudospectral, 2/3-rule dealiasing | Joshi/Diamessis lecture notes, ch. 2 |
| z | Legendre–Gauss–Lobatto collocation (default) or Chebyshev–Gauss–Lobatto, `Nz+1` nodes | Diamantopoulos, Diamessis & Stastna (2021); Karniadakis & Kirby, §3.1 |
| Boundary conditions | Imposed weakly by a penalty term | Hesthaven (2000), §3 |
| Time | Explicit fractional-step (velocity-projection) formulation, order 3 | Diamantopoulos et al. (2021), §3; Karniadakis, Israeli & Orszag (1991) |
| Wave makers | Virtual forcing pedal, extended to 3-D | Zhou & Diamessis (2013); Aksu (2017), Appendix A |
| Parallelism | Slab decomposition, global transposes with `MPI_Alltoallv` | Karniadakis & Kirby, ch. 10 |
| Libraries | FFTW3, BLAS (`dgemm`) and LAPACK (`dgeev`) | Tuğluk thesis, §3.4 |

### Fractional steps

Each time step follows the formulation of Diamantopoulos et al. (2021), §3:

1. **Explicit advective step.**
   `û = Σ a_j u^{n−j} + Δt Σ b_j N(u^{n−j})`, j = 0, 1, 2, where N contains the nonlinear
   (divergence form), Coriolis, buoyancy, sponge and wave-maker terms. The buoyancy is
   advanced the same way.
2. **Pressure step.** `∇²p = ∇·û/Δt`, with the Neumann condition `∂p/∂z = Σ b_j N_z^{n−j}`
   on the walls (the viscous, rotational part vanishes on flat free-slip walls), then
   `û̂ = û − Δt ∇p`.
3. **Viscous step.** The Helmholtz equation of their Eq. (5),
   `−α ∇²u^{n+1} + u^{n+1} = f`, with `α = νΔt/γ0` and `f = û̂/γ0`. The buoyancy obeys the
   same scalar Helmholtz equation with `α = κΔt/γ0`.

The coefficients are `γ0 = 11/6`, `a = (3, −3/2, 1/3)` and `b = (3, −3, 1)`, with first-
and second-order versions for the first two steps.

An exponential filter on the highest modal (Legendre or Chebyshev) coefficients is applied
to `û` before the pressure step, so the projected field stays solenoidal. The filter is
required: without it, the near-inviscid computation develops a slow grid-scale instability
(see the validation table below). The default filter is

- `alpha = 36`, order 16, acting above 65% of the spectrum.

It leaves resolved scales unchanged; the energy difference in Test 2 is 3×10⁻⁷.

### Boundary conditions

The top and bottom walls at `z = ±Lz/2` are free-slip, in the Laplacian formulation:
`∂u/∂z = ∂v/∂z = 0` and `w = 0`, which is exact for flat walls (Diamantopoulos et al.
2021, §4). The buoyancy satisfies `b = 0`. In the collision runs the walls lie inside
sponge layers.

The penalized second-derivative operator `A = D² − τ Q B` is diagonalized once,
`A = V Λ V⁻¹`. As a result, every Helmholtz and Poisson problem `(A − μ) u = r`, for every
horizontal wavenumber and time step, is solved by two matrix products, with a single BLAS
call for all columns.

The penalty strengths are:

- Dirichlet: `τ = c/h²`;
- Neumann: `τ = c/h`;

where `h = (Lz/2)/Nz²` and `c = 1`. If the penalized spectrum is not real, which happens
for Legendre nodes with `Nz ≳ 140`, nearby values of `c` are tried (0.5 works). The scheme
is consistent for any `c` above the stability bound. The Neumann operator has exactly one
zero eigenvalue, the mean pressure, which is set to zero.

### Parallel layout

In physical space each rank holds a set of z-planes. After the 2-D FFT of every plane, a
global transpose gives each rank a set of `kx` lines with complete z-columns, so all
z-operations are local.

The number of MPI ranks may not exceed `Nz+1` or `Nx/2+1`. On 2 cores, the run of
`cases/collision_phi90.txt` takes 0.47 s per step on 1 rank and 0.26 s per step on 2 ranks.

### Wave makers: virtual forcing pedal (`wavemaker = pedal`, default)

This is the forcing pedal of Zhou & Diamessis (2013) used in Aksu (2017, Appendix A),
written in the frame (ξ along the horizontal wavevector, η across it, z), with
`φ = k·(x − x_c) − ωt` and `κ = |k_h|`:

```
F_w  = (Uf/T) F cos φ
F_ξ  = (Uf/T) [ −(k_z/κ) F cos φ − (1/κ) ∂F/∂z sin φ + (k_z/κ²) ∂F/∂ξ sin φ ]
F_b  = (Uf/T) (N²/ω) F sin φ          (F_ρ = −(ρ0/g) F_b)
F    = exp[−ξ'²/(2σξ²) − η'²/(2ση²) − z'²/(2σz²)]
```

Here the primed coordinates are measured from the pedal centre, at distance `distance`
upstream of the collision point along the ray, and `T = 2π/ω`. The forcing is ramped on
by `R(t) = 1 − exp(−t²/t_r²)`.

- **Solenoidal forcing.** The two derivative corrections make the momentum forcing
  solenoidal to first order in 1/(κσ) (checked symbolically); the projection removes the
  rest.
- **Direction of the beam.** The density forcing is in phase with the free-wave density,
  which selects the beam propagating along +Cg. With the opposite sign, the pedal radiates
  the beam in the opposite direction.
- **Choice of `Uf`.** It follows from the steady envelope equation along the ray through
  the pedal centre (Aksu 2017, Eqs. 25–26):
  `A0 = c (Uf/T) √(2π) / √(ĉ·Σ⁻¹·ĉ) / |Cg|`, where `c` is the projection of the
  leading-order forcing vector on the free wave in the energy norm (c = 1 for f = 0).
- **Viscous compensation.** With `viscous_compensation = 1`, the viscous decay
  `exp(−(ν+κ)|k|² d/(2|Cg|))` between the pedal and the collision point is compensated, so
  that `A0` is the nominal amplitude at the collision.
- **Delivered power.** The pedal delivers about 65% of the nominal power for κσ ≈ 2π
  (narrow, isotropic pedal), with the correct polarization and no beam radiated backwards.
  The analysis therefore uses the measured beams.

`wavemaker = polarized` selects the earlier body force with the full free-wave
polarization (Gaussian of width `sigma` across the ray and `length` along it).

## Build

The solver needs an MPI C++ compiler, FFTW3, BLAS/CBLAS (e.g. OpenBLAS) and LAPACK.

```
make                                # uses mpicxx, -lfftw3 -lopenblas -llapack
make LIBS="-lfftw3 -lblas -llapack" # with reference BLAS
```

On Ubuntu, install `libopenmpi-dev openmpi-bin libfftw3-dev libopenblas-dev`.

## Run

```
export OPENBLAS_NUM_THREADS=1
mpirun -np 2 ./igwdns cases/collision_phi90.txt
```

The post-processing is written in MATLAB (R2015a or later, or Octave): run `post/dnsPost.m`
after the simulations (see below).

The file `cases/slurm_example.sh` is a job script for a cluster.

`checkpoint_every` writes restart files, one per rank. `restart = 1` continues a run, and
needs the same number of ranks.

## Input keys (`key = value`, `#` starts a comment)

**Grid and physics**

| Key | Meaning |
|---|---|
| `Nx, Ny, Nz` | Fourier points in x and y (even); Chebyshev degree in z (`Nz+1` nodes) |
| `Lx, Ly, Lz` | Domain size, with z in [−Lz/2, Lz/2] |
| `f, N` | Coriolis parameter and buoyancy frequency (examples: `N = 1`, `λx = 1`) |
| `nu, kappa` | Viscosity and diffusivity |

**Time stepping and numerics**

| Key | Meaning |
|---|---|
| `dt, nsteps, order` | Time step, number of steps, splitting order (1–3) |
| `linear` | `1` drops the nonlinear terms (linear control runs) |
| `filter, filter_alpha, filter_order, filter_cutoff` | Chebyshev filter (default on) |
| `z_basis` | `legendre` (default) or `chebyshev` |
| `penalty_dirichlet, penalty_neumann` | Penalty constants (default 1) |

**Sponge layers**

| Key | Meaning |
|---|---|
| `sponge_strength, sponge_x, sponge_y, sponge_z` | Damping rate and widths of the sponge layers |

**Beams**

| Key | Meaning |
|---|---|
| `collision_x, collision_y, collision_z` | Point where the beam axes meet |
| `nbeams` | Number of wave makers |
| `beamI_omega` | Frequency |
| `beamI_kh` | Horizontal wavenumber |
| `beamI_azimuth_deg` | Horizontal propagation direction |
| `beamI_dir` | `+1` upward, `−1` downward |
| `beamI_sigma, beamI_length` | Beam width; pedal length along the ray (polarized model only) |
| `beamI_profile` | Transverse profile of the generated beam: `gauss` (default), `sech`, `supergauss` (same second moment as the Gaussian of width `sigma`, manuscript Eq. 24), or `sheet` (sheet-like beam; an option of the solver not used in the paper) |
| `beamI_sigma_h` | Horizontal width across the ray of a `sheet` beam (`sigma` is its width in the vertical plane of the ray; 0: uniform) |
| `beamI_amp` | w amplitude |
| `beamI_distance` | Distance of the wave maker from the collision point |
| `beamI_ramp` | Ramp time |
| `wavemaker`, `beamI_model` | `pedal` (default) or `polarized`, for all beams or one beam |
| `beamI_pedal_sx, beamI_pedal_sy, beamI_pedal_sz` | Pedal Gaussian widths along ξ, η and z (default `sigma`) |
| `viscous_compensation`, `beamI_viscous_compensation` | Compensate viscous decay up to the collision point (default 1) |
| `beamI_focus` | `1`: focused wave maker (Gaussian pedal). The horizontal width across the ray is made complex, `q = sigma^2 - i omega_zz d/|Cg|`, so that the lateral dispersion over the distance `d` brings the beam back to the ideal Gaussian tube of width `sigma` and w amplitude `amp` at the collision point (beam waist; default 0) |

**Output**

| Key | Meaning |
|---|---|
| `harmonic_omegas, harmonic_t1, harmonic_t2` | On-the-fly time-harmonic analysis (Hann window) of u, v, w, b, p |
| `segment_omega, segment_length, segment_stride, segment_t1, segment_t2, segment_fields` | Time-resolved harmonic analysis at one frequency: Hann windows of length `segment_length` every `segment_stride`, written as `seg_<field>_<k>.c64` (single precision) with their times in `segments.txt` |
| `harmonic_reduced` | `1`: keep u, v, w, p at the first two (mother-wave) frequencies and only w, p at the others, to save memory and disk on large grids (default 0) |
| `log_every, snapshot_every, checkpoint_every, final_fields` | Output control |
| `dump_forcing` | 1: write the complex wave-maker forcing of each beam (`forcing_<beam>_<u|v|w|b>.c128`) and stop, for the control-volume balance of the whole field (`run_cv_total.sh`, `post/controlVolumeTotal.m`) |
| `output_dir` | Output folder |

**Validation**

| Key | Meaning |
|---|---|
| `mode_test, mode_amp, mode_nx, mode_ny, mode_nz, mode_exact_history` | Exact standing-mode test |

## Output (`output_dir`)

- `log.txt` — energy, max |div u|, max |u| and max |w| on the walls.
- `meta.json` — grid, Chebyshev nodes and quadrature weights, beams and inputs.
- `harm_<var>_<i>.c128` — complex amplitude `Q` with `q = Re[Q e^{−iωt}]` for the i-th
  harmonic frequency, as a complex128 array `[z][y][x]`, x fastest, z from top to bottom.
- `snap_<var>_<step>.f32` and `final_<var>.f64` — physical fields.

`post/readRunMeta.m` and `post/readHarmonic.m` read these; `post/fluxVector.m`, `post/planeFlux.m`,
`post/fluxDirection.m` and `post/beamMeasure.m` compute energy fluxes, directional spectra and
the flux of a beam through a slab normal to its ray.

## Post-processing and comparison with the theory (MATLAB)

All the post-processing is in `post/` (MATLAB R2015a or later, or Octave); it uses the theory
functions of `../MATLAB Codes/functions`. `post/dnsPost.m` runs every analysis of the
manuscript on the simulations in `runs/` and writes

1. the tables that `MATLAB Codes/main.m` overlays on the theory (`MATLAB Codes/dnsdata/*.txt`,
   read by `functions/readData.m`), including the control-volume energy budget of section V F;
2. the figures of the simulations: `Grid` (grid and sponge layers), `MotherWaves3D`,
   `MotherWavesCompact` (mother waves), `ConicalSections` and `HeadOnSections` (head-on collision, simulation against the theory of `collisionFieldPlanes.m`), in `../figs`;
3. the numbers quoted in the manuscript, in `post/dnsPost_log.txt`.

Its options select the Gaussian runs, the figures and the runs with sech and super-Gaussian
mother waves. The main functions are:

| Function | Purpose |
|---|---|
| `ttSecondaryFlux`, `ttSecondaryFluxGeneral`, `ttSecondarySpectrum`, `ttWidthMatrix` | tube-beam solution: exact Gaussian spectrum of the forcing of two beams (ideal or laterally dispersed) and the radiated flux and spectrum; they reproduce `conicalFlux.m` of the manuscript code to all printed digits |
| `beamMeasure` | power, width and amplitude of a mother beam on a slab normal to its ray, just before the collision |
| `collisionSweep`, `refSweep`, `surfaceData`, `raySamples` | flux and direction of the downward sum-frequency beams on horizontal planes and at the distances s along their rays |
| `difAnalysis`, `cylinderFlux` | difference-frequency beams through vertical cylinders |
| `conicalHeadon`, `conicalCodir` | conical waves |
| `phaseAnalysis`, `forcingPhase` | phase of the secondary beams relative to the theory and to the simulated forcing |
| `controlVolumeBudget` | control-volume energy budget of a secondary harmonic (manuscript Eqs. 55–58, Table VI) |
| `motherWaves`, `singleBeamTheory`, `beamSections`, `carrierShift` | generated mother waves against the steady envelope with lateral dispersion |
| `alphaScaling` | α² scaling of the transfer |
| `rbfInterp` | local multiquadric radial basis function interpolation (Aksu 2016, MSc thesis, Cornell University, section 3.2), extended to 3-D |
| `exportRunGeometry` | geometry of the simulated collisions for the profile theory of `main.m` |

### Additional collisions (`post/newCases.m`, `post/newRunsAnalysis.m`)

`post/newCases.m` writes the case files of six further collisions, and `post/newRunsAnalysis.m`
compares them with the theory (log `post/new_runs_log.txt`, table
`MATLAB Codes/dnsdata/dns_new_runs.txt`, figure `../figs/NewRuns.jpg` by `post/newRunsFigure.m`):

| Case | Configuration |
|---|---|
| `wide_phi60` | configuration A, φ = 60°, κσ = 2.5π, focused wave makers: negligible lateral dispersion and thin-beam effects (160 × 160 × 241 points) |
| `cancel_sum_phi135` | k_z1 + k_z2 = 0: ω₁ = 0.5 up, ω₂ = 0.4 down, κ₂ = 0.756 κ₁, φ = 135° |
| `cancel_dif_phi30`, `cancel_dif_phi90` | k_z1 = k_z2, both beams from below: ω₁ = 0.5, ω₂ = 0.3 (φ = 30°, domain 18 λx) and ω₂ = 0.4 (φ = 90°) |
| `cutoff_sum_phi90` | ω_s = 0.97 N: ω₁ = 0.55 up, ω₂ = 0.42 down, φ = 90° |
| `cutoff_dif_phi20` | ω_d = 1.2 f, f/N = 0.1: ω₁ = 0.7 up, ω₂ = 0.58 down, φ = 20° |

| Function | Purpose |
|---|---|
| `ttSecondaryFluxRot` | tube-beam solution with background rotation (forcing from the rotating polarizations, residue W = i σ_w^n N_n /(2ω|Cg_z|)); equals `ttSecondaryFluxGeneral` for f = 0 |
| `newRunAnalysis` | one secondary beam: flux on planes or cylinders, direction, phase relative to the theory, viscous decay |
| `uvFromP` | horizontal velocity of a free harmonic from its pressure (when only w and p are stored) |
| `focusCheck` | cross-section of a single beam at the collision point (focused wave maker) |

## Validation (results in `results/`)

| Test | Result |
|---|---|
| Exact standing inertia-gravity mode (linear, f = 0.1, ν = 10⁻³), dt = 0.04 / 0.02 / 0.01 | relative error 2.3×10⁻⁴ / 2.9×10⁻⁵ / 3.6×10⁻⁶ (third order); max \|div u\| ≈ 3×10⁻¹⁶ |
| Same mode, small dt, Nz = 10 / 14 / 18 / 24 | Legendre: 1.0×10⁻² / 1.3×10⁻⁴ / 6.6×10⁻⁷ / 1.1×10⁻⁸; Chebyshev similar (spectral convergence) |
| Same tests on 1 and 2 MPI ranks | identical to all digits |
| Nonlinear mode, amplitude 0.05, ν = 10⁻⁶ | energy loss 8.0×10⁻⁴ over t = 20, against the viscous estimate 8.9×10⁻⁴; 1 and 2 ranks bitwise identical |
| Nonlinear mode without the filter | grid-scale growth after t ≈ 40; with the filter, stable, \|div u\| ≈ 10⁻¹³ |
| Single beam from the forcing pedal (ω = 0.5, κσ = 2π) | radiated along +Cg only (no backward beam); polarization within 1% of theory; power constant along the ray to ±3% |
| Single ω₁ beam of the collision (`cases/single_beam_w1.txt`, κσ = 1.5π), against the steady envelope with lateral dispersion | L₂ error of w in the effective cross-section r⊥ ≤ 2σ: 8–10% along 8.7 λx of ray (envelope 4%); tube beam without dispersion: 24% at x_c, 54% at s = 6.2 λx; energy flux through the cross-section 0.95–0.96 of theory |
| Sample beams B, C, D against the steady envelope with lateral dispersion | L₂ error of w 5.2% / 15% / 5.4% (envelope 2.7% / 3.9% / 3.0%); flux 0.92–0.99 of theory; residual = carrier shift Δk ≈ 1/(σ²\|k\|) of the pedal (measured 0.077 / 0.43 / 0.047 vs 0.085 / 0.37 / 0.054) |
| Reference configuration (θ₁ = 35° up, θ₂ = 20° down, κσ = 1.5π, α = 1.9×10⁻³), φ = 30/60/90/120/150° (`cases/ref_phi*.txt`, manuscript Fig. 15) | downward sum-frequency F⁻/(α²P₁) = 2490 / 704 / 78.8 / 3.5 / below detection, against 2460 / 621 / 70.3 / 3.48 / 0.08 (tube theory, nominal beams); direction within 1.1–2.6° of the tube theory; no upward beam. Flux measured on z_c − 2.1 … z_c − 1.5, below the forced response (`post/refSweep.m`) |
| Conical waves, κσ = π, α = 2×10⁻³ (`cases/conical_headon.txt`, `cases/conical_codir.txt`, manuscript Fig. 16) | head-on, downward ω₁+ω₂: F/(α²P₁) = 15.2, directions within |ψ| ≤ 90° with maxima at ±72° as predicted; tube theory 33, with laterally dispersed beams 18.5 (`ttSecondaryFluxGeneral`); no upward waves. Co-directional, upward ω₁−ω₂: ≤ 0.33 in the predicted lobes (cylinder r = 2.5–3 λx), against 56.9 (tubes) and 0.008 (dispersed beams) (`post/conicalHeadon.m`, `post/conicalCodir.m`) |
| Difference-frequency beams of manuscript Fig. 9(c,d) (`cases/dif_*.txt`, Nz = 224): upward, θ₂ = 14°, φ = 90/120/150°; downward (two upward beams), θ₂ = 11°, φ = 60/90/120° | F/(α²P₁) extrapolated to the collision for viscous decay: 30 / 6.5e3 / 3.9e4 against 30 / 5.6e3 / 6.8e4, and 854 / 1.37e4 / 7.1e3 against 1.17e3 / 1.55e4 / 6.4e3 (tube theory); directions within 0.3–3.4° of the tube theory, which departs from the geometric constraints by up to 24°. Measured through cylinders r = 2–3 λx (`post/difAnalysis.m`); theory curves: `post/theoryCurve.m` |
| Phases of the secondary beams (`post/phaseAnalysis.m`: Θ_DNS − Θ_th = arg Σ W W_th* on the measurement surfaces, W_th synthesized by `ttSecondarySpectrum`) | sum-frequency beams lag the ideal-tube phase by 23–56°, within 9° of the theory for laterally dispersed mother waves (Gouy phase of the beams); difference-frequency beams within 9° of both (the beam phases cancel in W₁W₂*) |
| Manuscript configuration across φ (`cases/collision_phi{30,60,120,150}.txt`, α = 10⁻³; `post/collisionSweep.m`) | downward ω₁+ω₂ flux F/(α²P₁): φ = 30° 5.8–9.5×10⁴ (theory 1.28×10⁵; 9 % of the power transferred, mother waves depleted), 60° 3.3–5.1×10⁴ (5.56×10⁴), 120° 389–437 on z_c − z = 1.5–2.1 (432), 150° 2.4–3.7 (4.3, detection limit 2); direction within 0.3–1.6° of the tube theory, 5° and 21° beyond the wedge at 120° and 150° |
| Phase vs. obliqueness (relative to the nominal tube beams) | downward ω₁+ω₂ beam of the manuscript configuration: Θ_DNS = 239, 240, 240, 220, 186° at φ = 30, 60, 90, 120, 150°; tube theory 263–267°; laterally dispersed beams within 4° |
| Collision, α = 0.95×10⁻³, pedal: mother-beam powers at the collision | 0.97 and 0.96 of nominal (viscous decay compensated) |
| Collision: downward sum-frequency flux F⁻/(α²P₁) | 8.9–11.3×10³ on planes z = −0.6 … −1.8, against 8.7×10³ (tube theory, measured beams) |
| Collision: upward sum-frequency beam | none radiated (flux decays away from the collision), as the theory predicts |
| Collision: direction of the downward beam | directional spectrum centred at ψ = 42.2°; theory 41.0°, wedge criterion 40.5° |
| Collision: α doubled | F/P₁ grows by 3.85, against 4 for the α² law; the shortfall matches α²F/P ≈ 0.04 |

Mother waves: `post/motherWaves.m` compares a single-beam run with the steady envelope with lateral
dispersion, and `post/carrierShift.m` measures the carrier-wavenumber shift of the generated beams.
Sample beams: `cases/single_beam_B.txt` (ω = 0.3, down, κσ = 1.5π, azimuth 90°),
`cases/single_beam_C.txt` (ω = sin 35°, up, κσ = π, azimuth 45°), `cases/single_beam_D.txt`
(ω = sin 20°, down, κσ = 2π, azimuth 0°); 15–25 min each on 2 cores.
The cross-sections normal to the ray are evaluated with the local multiquadric radial
basis function interpolation of `post/rbfInterp.m` (Aksu 2016, MSc thesis, Cornell University,
section 3.2), extended to 3-D: 200 nearest grid points per patch, c = 2 r_min; it agrees with
the spectral interpolation to 0.5% (L₂). The run takes about 25 min on 2 cores.

`results/pedal_phi90_*` hold the current runs (pedal, Legendre nodes). The folders
`results/collision_phi90_*` are the earlier runs with the polarized body force and
Chebyshev nodes; they give the same results to within a few per cent.

### Known limitations of the 2-core runs

- **Difference frequency.** The difference-frequency waves (ω = 0.2N) have a vertical
  wavelength of about 0.14 λx, which the 145-point Chebyshev grid does not resolve. Their
  measured flux is not reliable. `cases/collision_phi90_highres.txt` (Nz = 288) is set up
  for a cluster.
- **Divergence at the walls.** The splitting leaves a divergence of about 10⁻⁵ at the
  walls, inside the sponge layers. In the interior it is about 10⁻⁵ of |grad u|
  .
- **Beam shape.** A narrow generated beam is not an exact Gaussian tube: it is
  monochromatic, so its spectrum lies on the dispersion cone. This, together with the
  width measured from flux moments, is the most likely reason for the remaining 2–29%
  difference in the absolute secondary flux.

### Figures of the manuscript

The theory figures of the Results section (directions, phases, sum-frequency fluxes, flux maps
and conical waves) are drawn by `MATLAB Codes/main.m`, which overlays the simulation results
written by `post/dnsPost.m`. The figures of the simulations themselves (grid and sponge layers,
mother waves, conical sections) are drawn by `post/dnsPost.m`. The steadiness of the secondary
beam far from the collision region is tested with `cases/collision_phi90_late.txt` (the
right-angle collision with a later averaging window).

### Transverse profiles

`cases/*_sech.txt` and `cases/*_sg.txt` repeat every collision and the single ω₁ beam with sech
and super-Gaussian mother waves (`beamI_profile`). The solver can also generate sheet-like
mother waves (`beamI_profile = sheet`, example input `cases/sheet_phi90.txt`); this option is not
used in the paper, whose simulations all use tube beams.
