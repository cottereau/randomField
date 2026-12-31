# randomField

Fortran/MPI library that generates random fields with a prescribed first-order marginal
distribution and correlation structure, on structured grids or on unstructured meshes.
It can be used alone or to generate the material properties of SEM.

The parallel sampling scheme implemented here is described in [1]. **Please cite this article
if you use the library.** The FFT method scales to very large domains; the spectral method of
Shinozuka and Deodatis [2, 3] and the randomization method are also available.

This same README is kept in the standalone repository and in the copy inside SEM.

## Contact

* [Luciano de Carvalho Paludo](mailto:luciano.de-carvalho@ecp.fr)
* [Lucio de Abreu Correa](mailto:labcorrea@gmail.com)
* [Régis Cottereau](mailto:cottereau@lma.cnrs-mrs.fr)

Contributors (by order of first commit): R. Cottereau, L. Paludo, V. Bouvier.
Initially developed at laboratoire MSSMat (Ecole Centrale Paris - CNRS).

## Installation

Requirements: CMake >= 3.12, a Fortran and a C compiler, MPI, HDF5 with Fortran, and
FFTW3 built with MPI support.

```
cmake -S . -B build
cmake --build build -j 4
cd build && ctest
```

This creates `build/randomField`, `build/statistics` and the library `build/libRF.a`.
Optionally, `cmake --install build --prefix <folder>` copies the executables to `<folder>/bin`.

**macOS**

```
brew install cmake gcc open-mpi hdf5 fftw
```

Homebrew is searched first, so an Anaconda in the PATH does not get in the way.

**Clusters (environment modules)**

Load the modules before running CMake. Names change from one cluster to another:

```
module load cmake gcc openmpi hdf5 fftw
FC=gfortran cmake -S . -B build        # Intel: FC=ifort or FC=ifx
```

* HDF5, FFTW and the MPI library must be built with the compiler you are using.
* The libraries are found through the usual variables set by the modules (`HDF5_ROOT`,
  `HDF5_HOME`, `FFTW_ROOT`, `FFTW_HOME`, `CPATH`, `LD_LIBRARY_PATH`, EasyBuild's `EBROOT...`).
  If one is not found, give its path: `-DHDF5_ROOT=/path -DFFTW3_ROOT=/path`.
* After changing modules, use a new build folder: CMake remembers the previous paths.
* `ctest` starts MPI processes. Run it inside a job if this is not allowed on the login node.

**Serial or parallel HDF5**

Both work with any number of MPI processes, and give the same file for the same number of processes. CMake detects which one
it has and prints it:

| HDF5 | Writing |
|---|---|
| parallel | collective (MPI-IO). Recommended for large fields and many processes |
| serial | the processes write in turns, one after the other |

A parallel HDF5 is preferred when CMake finds both; `-DHDF5_PREFER_PARALLEL=OFF` changes that.

**Inside SEM**

```
cmake -S SEM -B build -DOPT_RF=ON
```

The executables are created in `build/randomField/`.

Other options: `-DRF_LOG=ON` writes one log file per process; `-DCMAKE_BUILD_TYPE=Debug`.

## Definition of the correlation length

`corrL` ($\ell_c$) is given for each direction, in the units of the coordinates. It is the
integral of the correlation $R$ along that axis, which is twice the integral from 0 because $R$
is symmetric:

```math
\ell_c = \int_{-\infty}^{+\infty} R(r)\,\mathrm{d}r = 2\int_{0}^{+\infty} R(r)\,\mathrm{d}r
```

For the Gaussian model:

```math
R(x,y,z) = \exp\left(-\pi\left[\frac{x^2}{\ell_{c,x}^2}+\frac{y^2}{\ell_{c,y}^2}+\frac{z^2}{\ell_{c,z}^2}\right]\right)
```

The definition is the same for all the models, in 1D, 2D and 3D, with two exceptions: the Cosine
model, which has no finite integral, and the Monodisperse model, where `corrL` is only the unit
of the sphere diameter `sphere_D`.

The same Gaussian field gives other numbers under other definitions: 0.5 `corrL` for the integral
from 0 to infinity, and 0.56 `corrL` for the distance where $R = 1/e$.

> **Results from older versions.** The FFT method (`method 4`, the one SEM uses) produced fields
> with about 1.8 times the requested correlation length. Asking for 5 m gave about 9 m. This is
> corrected: if you were halving the input to compensate, enter the true value now.
>
> The Exponential, von Karman, Power Law, Low-Pass and Triangular models used other definitions of
> `corrL` in some dimensions (between 0.8 and 2 times the present one, depending on the model).

## Options

| `corrMod` | Correlation model | | `margiFirst` | First-order marginal |
|---|---|---|---|---|
| 1 | Gaussian | | 1 | Gaussian |
| 2 | Cosine | | 2 | Lognormal |
| 3 | von Karman | | 3 | Gamma |
| 4 | Exponential | | 4 | Weibull |
| 5 | Power law | | 5 | Uniform |
| 6 | Low-pass | | | |
| 7 | Triangular | | | |
| 8 | Monodisperse spheres | | | |

The spectra are in `set_SkVec` (`SRC_LIB/spectra_RF.f90`). Two models take extra parameters:

| Parameter | Model | Meaning | Default |
|---|---|---|---|
| `hurst_nu` | von Karman | Hurst exponent (0.5 = exponential) | 0.5 |
| `sphere_eta` | Monodisperse | volume fraction, between 0 and 0.74 | 0.2 |
| `sphere_D` | Monodisperse | sphere diameter, **as a fraction of `corrL`** | 1.0 |
| `use_verlet_weis` | Monodisperse | Verlet-Weis correction (`T` or `F`) | `T` |

`method`: 2 = Shinozuka, 3 = randomization, 4 = FFT (recommended).

## Use with SEM

1. Generate the mesh. The mesher writes `domains.txt`.
2. Write `random.spec` in the same folder.
3. Run `mpirun -n <N> randomField` there. The properties are written in `./mat/h5`.
4. Run SEM. In `material.spec`, the material refers to these files.

Example of `random.spec` (lines starting with `#` are comments):

```
# Number of random materials
1
# Material number
0
# Flag, and Vp Vs Density on the same line if the flag is 1
1 1400.0 700.0 2300.0
# Number of properties of this material
3
# Name    average corrMod corrL_x corrL_y corrL_z margiFirst CV  seed  [extra parameters]
"Density"  -1.0      1     30.0    30.0    30.0       2      0.3  1
"Kappa"    -1.0      1     30.0    30.0    30.0       2      0.3  2
"Mu"       -1.0      3     30.0    30.0    30.0       2      0.3  3    0.2
```

* Flag 1: the averages of `Density`, `Kappa`, `Lambda` and `Mu` are calculated from Vp, Vs and
  the density, and the "average" column is ignored. Flag 0: the "average" column is used.
* `CV` is the coefficient of variation. With 0 the property is constant.
* `seed`: a negative value takes the seed from the clock. Two properties with the same seed,
  model and correlation lengths are fully correlated.
* Extra parameters, optional: `hurst_nu` for model 3, `sphere_eta sphere_D use_verlet_weis` for
  model 8 (for example `0.3 0.8 F`). The ones left out at the end keep their default.

SEM always uses the FFT method.

## Use alone

Run `randomField` in a folder with three files. `tests/example` has a complete case.

`RF_main_input`:

```
$application 1
$timeFolder 0
$calculateCorrL 1
$deleteSampleAfterStatistics 0

$nSamples 1

$mesh_input_1 "./mesh_input"
$gen_input_1  "./gen_input"
$out_folder_1 "./results"
$out_name_1   "example"
```

`timeFolder 1` adds the date to the name of the output folder. For more samples, increase
`nSamples` and repeat the last block with `_2`, `_3`...

`mesh_input` (one line per dimension):

```
$$nDim 3
$$meshMod 1
$Min   $Max    $pointsPerCorrL
0.0    200.0   5
0.0    200.0   5
0.0    200.0   5
```

`gen_input`:

```
$$nDim 3
$$Nmc 1
$$corrMod 1
$$margiFirst 1
$$localizationLevel 1
$nFields 1 1 1
$corrL 10.0 10.0 10.0
$$fieldAvg 100.0
$$fieldVar 25.0
$$method 4
$$seedStart 1
$overlap 5.0 5.0 5.0
```

* `fieldVar` is the variance, not the standard deviation.
* `nFields` divides the domain into independent blocks, glued over the length `overlap`
  (in number of correlation lengths). With `0 0 0` the division is automatic.
* Each block has its own random numbers. For the same seed and the same `nFields`, the field does
  not depend on the number of processes. The automatic division (always used by SEM) depends on
  it: the field changes, its statistical properties do not.
* The extra parameters are added as `$$hurst_nu 0.3`, `$$sphere_eta 0.3`, and so on.

The result is `results/h5/example.h5` (dataset `samples`), with `results/xmf/example.xmf` to
open it in ParaView. The average, variance and correlation can be checked with:

```
statistics < stat_input
```

`stat_input` is written by `randomField`.

## Known limitations

* `statistics` measures `corrL` up to the first zero of the correlation. Expect a few percent of
  difference with the input on a single field; the value has no meaning for the Cosine model.
* The FFT method works in 2D and 3D, not in 1D.

## Folders

| Folder | Content |
|---|---|
| `SRC_LIB`, `SRC_EXE` | library and main programs |
| `BLAS`, `RANDLIB`, `dcdflib` | third-party routines |
| `tests` | tests run by `ctest` (all correlation models and marginals), and an example |
| `MATLAB` | scripts to analyse fields and compare correlation models |

## References

1. de Carvalho Paludo, L., Bouvier, V. and Cottereau, R., Scalable parallel scheme for sampling
   of Gaussian random fields over very large domains, International Journal for Numerical Methods
   in Engineering 117 (8), 2019, pp. 845-859.
   [doi:10.1002/nme.5981](https://onlinelibrary.wiley.com/doi/abs/10.1002/nme.5981)
2. Shinozuka, M. and Deodatis, G., Simulation of multi-dimensional Gaussian stochastic fields by
   spectral representation, App. Mech. Rev. 49 (1), 1996, pp. 29-53.
3. Shinozuka, M. and Deodatis, G., Simulation of stochastic processes by spectral representation,
   App. Mech. Rev. 44 (4), 1991, pp. 191-205.
