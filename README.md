# 3D Frequency–Wavenumber Modeling (`omega_kx_ky_kz`)

**License:** MIT · **Language:** Fortran 90 · **Requires:** Intel MPI + Intel MKL

3D acoustic wavefield modeling solved directly in the **frequency–wavenumber domain**
$(\omega, k_x, k_y, k_z)$ rather than in space. The medium is expanded in a truncated
3D Fourier series, which turns the Helmholtz equation into a **dense complex linear
system** in wavenumber coefficients, solved once per frequency by LU factorization.

The purpose is **seismic inversion**. Because the solution is obtained for a complex
frequency $\omega = 2\pi f + i\sigma$, the same code serves both frequency-domain and
Laplace-domain (damped) waveform inversion. Once the wavefield is known, a shot gather
for any source–receiver geometry is obtained by convolution, without re-running the
modeling.

---

## 1. Requirements

| | |
|---|---|
| Compiler | Intel `mpiifort` (Intel oneAPI / Intel MPI) |
| Libraries | Intel MKL (LAPACK `cgetrf` / `cgetrs`, BLAS) |
| Parallelism | MPI over frequencies + OpenMP inside MKL |
| Memory | **Large.** See §5. The default setup needs a node with ≳ 128 GB. |

MUMPS and ParMETIS paths appear in the `Makefile` but the current main program uses
**MKL LAPACK only**; those entries can be dropped if the libraries are unavailable.

## 2. Build

Edit the library paths at the top of `Makefile`, then:

```bash
make            # builds one target at a time — see note below
```

**Note.** `Makefile` overwrites `TARGET`/`OBJECTS` four times, so `make` only builds the
last one (`snap_syn_freq_time.e`). Build each program by uncommenting the pair you want,
or compile directly:

**Important.** An FFT routine must be linked in; omitting it fails at link time with
undefined symbols. The commands below use the replacement `fft_mkl.f90` (recommended,
see §6-A). To use the originals instead, substitute `dfftcc.f90 fftcc.f90` — noting that
`fftcc.f90` is **fixed form** and needs `-fixed` even though it carries a `.f90`
extension.

```bash
mpiifort -O2 -assume byterecl -mcmodel=large -ftz -qopenmp \
         -o 3d_mkl_omega_kx_ky_kz.e \
         3d_mkl_omega_kx_ky_kz.f90 fft_mkl.f90 \
         -L$MKL_DIR -lmkl_intel_lp64 -lmkl_sequential -lmkl_core

ifort -O2 -assume byterecl -mcmodel=large -o 3d_full_fft.e \
      3d_full_fft.f90 fft_mkl.f90
ifort -O2 -assume byterecl -mcmodel=large -o 3d_inverse_full_fft.e \
      3d_inverse_full_fft.f90 fft_mkl.f90
ifort -O2 -assume byterecl -mcmodel=large -o snap_syn_freq_time.e \
      snap_syn_freq_time.f90 fft_mkl.f90
ifort -O2 -o model.e          model.f90
ifort -O2 -o 3d_make_model.e  3d_make_model.f90
```

## 3. Pipeline

```
  model.f90            3d_make_model.f90
      |                        |
   velocitying          sponge.bin, fxyz.bin
      \                       /
       \                     /
        +--- 3d_full_fft.e --+          <- input: 3d_full_fft.dat
                   |
        vp_coeff.asc, damp_coeff.asc, fxyz_coeff.asc
                   |
      3d_mkl_omega_kx_ky_kz.e           <- MPI, one frequency per rank
                   |
        true_wavefield/true.FFFFF.SSSSS , conect.dat
                   |
       3d_inverse_full_fft.e            <- back to space
                   |
        snap3d/ , real_snap3d/ , freq_sponge_trace.asc
                   |
        snap_syn_freq_time.e            <- frequency -> time
                   |
        time_trace_x_y_slice_z_85_sponge_25.bin
```

Run:

```bash
./model.e                     # optional: constant-velocity test model
./3d_make_model.e             # sponge + source binaries
./3d_full_fft.e               # forward 3D Fourier transform of the model
mpirun -np <N> ./3d_mkl_omega_kx_ky_kz.e
./3d_inverse_full_fft.e
./snap_syn_freq_time.e
```

`N` may be up to `nfreq` (28 in the default setup); frequencies are distributed as
`ifreq = 1+ipe, nfreq, npe`.

## 4. Input files

### `3d_full_fft.dat` — read by `3d_full_fft.e`

```
676,676,201                       nxe, nye, nze        grid size
24,24,8                           nkx, nky, nkz        wavenumber truncation
0.02,0.02,0.02                    dx, dy, dz           grid spacing
salt_201x676x676_km**2.bin        input  : velocity model (binary)
vp_coeff.asc                      output : velocity coefficients
sponge.bin                        input  : absorbing sponge (binary)
damp_coeff.asc                    output : sponge coefficients
fxyz.bin                          input  : source distribution (binary)
fxyz_coeff.asc                    output : source coefficients
```

### Binary model files

Direct access, record length `4*nze`, one record per `(ix,iy)` with `iy` slowest:

```fortran
irec = 0
do iy = 1, nye
  do ix = 1, nxe
    irec = irec + 1
    write(11, rec=irec) (v(ix,iy,iz), iz=1,nze)
  enddo
enddo
```

`real*4`, native byte order. Velocity units follow the model file (km/s in the
distributed salt model, with `dx` in km).

### `*_coeff.asc` — read by the main program

```
nxe nye nze
nkx nky nkz
dx  dy  dz
dkx dky dkz
np
<index>  <Re>  <Im>          format (i10,1x,2(1x,e14.7)), np lines
```

where

```
np = (2*nkx+1) * (2*nky+1) * (2*nkz+1)
```

### `conect.dat` — written by the main program, read by the two post-processors

```
fmax   nfreq   df
```

## 5. Derived parameters and cost

The main program derives its frequency sampling from the grid:

```
dxx   = (nxe*dx) / (2*nkx+1)      effective sampling of the truncated series
fmax  = 1.5 / (2*dxx)
dt    = 1 / (2*fmax)
tmax  = 10.0                       (set for convenience; may be changed)
df    = 1 / tmax
nfreq = fmax/df + 1
```

With the default input this gives

| | |
|---|---|
| `np` | 40 817 |
| `dxx` | 0.2759 km |
| `fmax` | **2.7182 Hz** |
| `df` | 0.1 Hz |
| `nfreq` | 28 |

matching the distributed `conect.dat`.

**Wavenumber truncation.** `nkz` is lower than `nkx, nky` because it follows the grid
aspect ratio, not because of memory. With a `676 × 676 × 201` model the depth axis is
about 1/3.36 of the horizontal ones, so the truncation is scaled by the same factor
(`24/8 = 3`), making the effective sampling nearly isotropic: `dxx = dyy = 0.2759` km
against `dzz = 0.2365` km. Keep this principle for other grids — scale the truncation
orders with the grid dimensions so that the three effective samplings match.

**Memory.** The impedance matrix is *dense*: `np × np` `complex(4)` = **13.3 GB**, and
`tmp_array(np, 2*np-1)` is **26.6 GB**. With `aa`, `cc`, `impedance` and `tmp_array`
allocated simultaneously the peak is roughly **66 GB per rank**. Raising `fmax` means
raising `nkx`, and cost grows as `np^3` for the factorization — this is the binding
constraint on the usable frequency band.

## 6. Numerical settings

- **Complex frequency.** `omega = cmplx(2*pi*ifreq*df, 0.1)`. The imaginary part damps
  the wavefield; setting it to zero gives pure frequency-domain modeling, and larger
  values give Laplace-domain (damped) wavefields for early-arrival driven inversion.
- **Source wavelet.** First-derivative Gaussian, `fdgaus`, cutoff `fmax`.
- **Absorbing boundary.** Sponge layer, `npml = 20`, `dampmax = 0.98`, applied as
  `sponge = 2*(1-d)/d * rho^3/dt` with `d` the separable taper (`3d_make_model.f90`).
- **Source position.** `fxyz(338,338,101) = 1.0`, i.e. the grid centre in `x`,`y`.
- **Solver.** LAPACK `cgetrf` (LU) then `cgetrs`, single precision complex.

## 6-A. FFT routines — provenance and replacement

`dfftcc.f90` and `fftcc.f90` appear to derive from IMSL's `FFTCC` family and their
**provenance is unconfirmed**. If the code is to be published or submitted with a paper,
replacing them is the safe course.

**Convention, verified by running the originals.** Both compute

    A(k) = sum_{j=0}^{n-1} a(j+1) * exp(+2*pi*i*j*k/n)

with a **positive exponent and no 1/n scaling** — the opposite sign from the usual
forward FFT. In numpy this is `np.fft.ifft(a) * n`; in MKL it is `DftiComputeBackward`
with the default scale of 1.0.

**Finding: the original `dfftcc` is not accurate to double precision.** It is declared
`complex*16`, but line 19 reads

```fortran
data rad/6.283185d0/, c30/.8660254d0/
```

and $2\pi$ truncated to seven digits carries a relative error of $4.9\times10^{-8}$,
which accumulates through the stages. Against a direct summation:

| | max relative error |
|---|---|
| original | $4\times10^{-7}$ |
| with the two constants corrected | $3\times10^{-15}$ |

Correcting two constants improves accuracy by eight orders of magnitude. Any result that
relied on this routine being double precision is worth rechecking.

**Replacement.** `fft_mkl.f90` provides both routines with **identical signatures** on
top of MKL DFTI — no additional dependency beyond the MKL already linked, **arbitrary
`n`** (odd, even, prime), and no change to any call site (`iwk`, `wk` are accepted and
ignored). The descriptor is cached and rebuilt only when `n` changes. Not thread safe;
the current code calls it serially.

```bash
ifort -O2 -I${MKLROOT}/include -c fft_mkl.f90     # link fft_mkl.o instead of dfftcc.o fftcc.o
```

**Verification.** `test_fft_mkl.f90` compares against a direct sum at
`n = 2, 7, 8, 9, 13, 16, 60`, checking sign convention, scaling, and arbitrary-length
support at once; every line should read PASS.

**Alternatives.** FFTPACK5 (Swarztrauber, NCAR) supports arbitrary length and is freely
usable; FFTW also supports arbitrary length but is GPL.


## 7. Output

| Path | Content |
|---|---|
| `true_wavefield/true.FFFFF.SSSSS` | ASCII, `np` lines: `index  Re  Im` — wavenumber coefficients per frequency `FFFFF` and shot `SSSSS` |
| `snap3d/freq_snap.FFFFF.SSSSS` | binary, `complex`, record length `8*nze` — frequency-domain snapshot in space |
| `real_snap3d/freq_snap.FFFFF.SSSSS` | binary, `real*4`, record length `4*nze` — real part only |
| `freq_sponge_trace.asc` | ASCII trace across the sponge for QC |
| `time_trace_x_y_slice_z_85_sponge_25.bin` | binary, time-domain `x–y` slice at `z=85` |

## 8. Using the result for inversion

The modeling produces the wavefield for a **point source at a single location**. For an
arbitrary acquisition geometry, a shot gather is obtained by convolving that wavefield
with the source signature and sampling at the receiver positions — no additional
factorization is required, since the LU factors of the impedance matrix are reusable
across right-hand sides. This makes the code suitable as the forward engine for

- **frequency-domain waveform inversion** — set the imaginary part of `omega` to zero,
- **Laplace-domain inversion** — increase the imaginary part of `omega`.

The usable band with the default grid is roughly **1 Hz to `fmax` ≈ 2.7 Hz**; reaching
5 Hz requires increasing `nkx`, `nky` (and therefore `np`) with the cubic cost noted
in §5.

## 9. Files

| File | Role |
|---|---|
| `3d_mkl_omega_kx_ky_kz.f90` | main solver (MPI) |
| `3d_full_fft.f90` | forward 3D Fourier transform of model, sponge, source |
| `3d_inverse_full_fft.f90` | inverse transform back to space |
| `snap_syn_freq_time.f90` | frequency → time inverse FFT |
| `model.f90` | constant-velocity test model generator |
| `3d_make_model.f90` | sponge and source binary generator |
| `dfftcc.f90`, `fftcc.f90` | original FFT routines (IMSL-derived, provenance unconfirmed — §6-A) |
| `fft_mkl.f90` | **MKL DFTI replacement; same signatures, arbitrary length** |
| `test_fft_mkl.f90` | verification program for the replacement |
| `module_fk.f90`, `module_fourierTR.f90`, `sponge.f90` | support modules |
| `3d_movie.f90` | movie frames, decimated by `ncut = 4` |
| `kx_kz_to_x_z_movie.f90` | 2-D $(k_x,k_z)\to(x,z)$ tool, not part of the current pipeline |
| `salt_201x676x676_km**2.bin` | 3-D salt velocity model, `real*4`, 367 MB |
| `3d_full_fft.dat` | input parameter file |
| `conect.dat` | `fmax`, `nfreq`, `df` written by the solver |

## 10. Velocity model

The 3D salt model used in the paper, `salt_201x676x676_km**2.bin`, is 367 MB and exceeds
GitHub's per-file limit, so it is **not stored in this repository**. Its size corresponds
exactly to $676\times676\times201$ `real*4` values in the layout of §4.

Two ways to obtain a model:

- **Test model, included.** `model.f90` writes a constant-velocity volume (`vp = 2.25`)
  of the same dimensions. This is enough to build, run, and verify the whole pipeline.
- **Salt model.** Available on request from the author, or from the archived dataset
  linked below.

<!-- After depositing the model on Zenodo, replace the line below with the DOI link. -->
*Salt model archive: (to be added)*

Any `real*4` binary in the layout of §4 with matching `nxe,nye,nze` may be substituted.

## 11. Citation

If you use this code, please cite:

> Shin, C. (2026). *3D frequency–wavenumber modeling for frequency- and Laplace-domain
> waveform inversion.* (manuscript in preparation)

## 12. Contact

Changsoo Shin — Department of Energy Resources Engineering, Seoul National University
· cssmodel@snu.ac.kr
