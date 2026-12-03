# nucqcd

nucqcd ("QCD in nuclei", formerly `physics-code`) is a collection of C++ (and some Fortran) libraries and
programs by Wim Cosyn for high-energy reactions on nuclei, from JLab to EIC energies, used to learn about the
strong force in nuclei. The libraries are used by the programs in `progs/`, which are both drivers and production
calculations. Where the code came from and who contributed is in [docs/HISTORY.md](docs/HISTORY.md).

## What it computes

- **Quasi-elastic knockout** A(e,e'p) on mean-field nuclei with final-state interactions in the Glauber (RMSGA)
  formalism, including short-range correlations (SRC) and color transparency (CT); transparencies of protons, rho
  mesons and pions; neutrino quasi-elastic scattering (charged and neutral current), with the ROMEA optical-potential model.
- **Deep inelastic scattering on the deuteron and He3**: inclusive cross sections with final-state interactions,
  tagged (spectator) DIS, the polarized deuteron (tensor asymmetry, light-front formalism), resonance models, the energy-momentum
  tensor convolution, and fits of F2 at large x.
- **Deuteron generalized parton distributions** (optional, through PARTONS), including diDVCS.

## Layout

The libraries are built in this order, each linking the ones before it (the target `MePhys` links all four libraries of `Tools`):

| Directory | Library | Contents |
|---|---|---|
| `Integrator/` | `libIntegrator` | Integration routines (`numint`: Romberg, adaptive cubature, and the Cuba methods, all behind `numint::cube`) |
| `Tools/` | `libToolsCore`, `libToolsKinematics`, `libToolsWaveFunctions`, `libToolsStructureFunctions` | Constants, vectors, spinors and gamma matrices; 2-to-2 and 2-to-3 kinematics; deuteron and He3 wave functions; nucleon and nuclear structure functions and PDFs |
| `Glauber/` | `libGlauber` | Mean-field nuclei, nucleon current operators, the ejected particle (`FastParticle`) and the FSI grids |
| `Knockout/` | `libKnockout` | A(e,e'p), rho and pion transparency, neutrino quasi-elastic cross sections |
| `DIS/` | `libDIS`, `libEvolution` | Inclusive and tagged DIS on the deuteron and He3, polarized deuteron, resonance models; QCD evolution (Fortran) |
| `GPD_Partons/` | `libGPD` (optional) | Deuteron GPD convolutions with PARTONS |

Everything is in the C++ namespace `nucqcd`; headers are included from the repository root, for example
`#include <Glauber/FastParticle.hpp>`. The other directories:

- `progs/`: the programs, one directory per topic: `onenucl` (A(e,e'p) cross sections and transparencies),
  `Obstest` (A(e,e'p) observables), `RhoTransparency` and `pionprog`, `pionestimate` (rho and pion transparency),
  `neutrinoQE`, `deepsdis` (DEEPS and BONuS structure functions, the b1 structure function), `incldis` (inclusive deuteron DIS with FSI),
  `poldeut` (polarized deuteron), `F2_largex_fit` (nuclear F2 at x > 1), `momdistr`, `2bodymom` and `SCX_test` (2-nucleon knockout and
  single charge exchange), `GPD` (needs PARTONS), `benchmark`, and `attic` (archived code, not maintained).
- `share/`: input data (see below). `tests/`: the test suite, see [tests/README.md](tests/README.md).
- `cmake/`, `scripts/`: build helpers and install scripts for Cuba, Minuit2 and PARTONS.
- `docs/`: [ROADMAP.md](docs/ROADMAP.md) (the cleanup plan, its status, and the investigations behind it), [HISTORY.md](docs/HISTORY.md),
  the integrator benchmark and a derivation. `manual/`: an old LaTeX manual (partly outdated).
- [LICENSE](LICENSE) and [THIRD_PARTY.md](THIRD_PARTY.md), see "License" below.

## Dependencies

Required: a C++17 compiler, a Fortran compiler, [CMake](https://cmake.org) 3.16 or newer, and [GSL](https://www.gnu.org/software/gsl/).

Downloaded and built by CMake at the first configure (network access needed; or install them yourself beforehand): Cuba 4.2.1
(with a small patch, `scripts/install_cuba.sh [prefix]`), cubature 1.0.4, Minuit2 (`scripts/install_minuit2.sh [prefix]`), and Catch2 for the tests.

Optional:
- **LHAPDF** with PDF sets (`-DLHAPDF_ENABLED=no` to skip it): needed for the `"LHAPDF:<set>"` and `"MSTW"` structure functions and for PARTONS.
- **PARTONS** (`-DPARTONS_ENABLED=yes`) and its dependencies for `GPD_Partons` and `progs/GPD`: `scripts/install_partons.sh` installs it, SFML 2.6, the
  LHAPDF sets and the property files in `~/.local`.
- **Doxygen** (and Graphviz) for `make doc`. **ROOT** only for the test `unit_vectors`. **MPI** only for two archived programs.

## Build, test, run

```bash
mkdir -p build && cd build
cmake -DCMAKE_CXX_COMPILER=g++ -DCMAKE_C_COMPILER=gcc -DCMAKE_BUILD_TYPE=Release -DBUILD_PROGS=yes ..
make install -j8          # libraries into <repo>/lib, programs into <repo>/bin
ctest -LE slow -j8        # unit and regression tests, about 30 s; `ctest -L slow` computes Glauber grids from scratch
make doc                  # API documentation (Doxygen) into doc/
```

Without `-DBUILD_PROGS=yes` only the libraries and tests are built by default; `make <program>` builds one program. The binaries find
their libraries through an RPATH, so run them from `bin/` after installing. Every program starts with `nucqcd::RunLog`: it writes the command
line, date, host and build (git version, flags, library versions) as `# ` comment lines, so that a result can be traced to the code that produced it.

Notes for running:
- The Glauber grids are expensive and are cached as files in `share/grids/` (or in `$NUCQCD_GRID_DIR`); the file name is the cache key and
  does **not** record the physics, so delete stale grids after changing it.
- `NUCQCD_CORES=N` sets the number of processes that fill the grids (default 4); Cuba's workers are set with `CUBACORES`.
- Programs take their input as command-line arguments; the first lines of each source file say which.

## Physics inputs that can be chosen by name

- **Deuteron wave functions** (`Deuteron::Wavefunction::CreateWavefunction`): `cdbonn`, `cdbonn87`, `paris`, `av18`, `av18b`, `nijm3`,
  `grossiib`, `grossl4`, `grosswjc1`, `grosswjc2`. **He3**: `AV18`, `AV18-UIX`, `AV18-TML`, `CDBonn`, `CDBonn-TML`.
- **Nuclei** (mean-field wave functions): He, C, O, Fe, Pb, Al, Cu, Au, Fe54, Ca40, Ca48 (`MeanFieldNucleus`).
- **Nucleon structure functions** (`NucleonStructure`): `CB` (Christy-Bosted), `SLAC`, `Alekhin`, `CTEQ`, `HMRS`, `MSTW`, `LHAPDF:<set>` (and with a
  polarized set, `LHAPDF:<set>:<polarized set>`), and combinations such as `CB+LHAPDF:CT18LO@4` (low W from the first, high W from the second).
- **Integrator** of the Glauber and knockout classes: `numint::IntegrationMethod` (`Romberg`, `Adaptive`, and the Cuba methods `Cuhre`, `Vegas`, `Suave`, `Divonne`).
  `Adaptive` is what the published results use; for the A(e,e'p) amplitude Divonne is the fastest, see [docs/integrator_benchmark.md](docs/integrator_benchmark.md).

## The data in `share/`

`share/input/` holds the mean-field wave functions of the nuclei, the correlation grids and other input; `share/he3/` the He3 wave functions;
`share/alekhin/` and `share/grsv/` the structure function grids; `share/expdata/` the DEEPS and BONuS data used by the fits; `share/gpd_deutgrids/` and
`share/nuclei/` more input and tables; `share/grids/` (not in git) is the cache of the Glauber grids. The origin of much of this data is not recorded,
see [THIRD_PARTY.md](THIRD_PARTY.md).

## Documentation

The class descriptions (Doxygen, `make doc`) are the main documentation and cite the papers where the models are described; the physics
conventions and units that the code does not always state are collected there as they are found. The cleanup of the code and what was
investigated along the way is in [docs/ROADMAP.md](docs/ROADMAP.md); start with its section "Where we are / next up".

## Citing

If you use results from this code, please cite the papers of the model that you use. The ones named in the class descriptions are:

- Deuteron inclusive DIS with FSI and the resonance model: W. Cosyn and M. Sargsian, Phys. Rev. C 84, 014601 (2011);
  W. Cosyn, W. Melnitchouk and M. Sargsian, Phys. Rev. C 89, 014612 (2014); off-shell amplitudes: M. Sargsian, Phys. Rev. C 82, 014612 (2010);
  S. Jeschonnek, Phys. Rev. C 78, 014007 (2008).
- Rho transparency: W. Cosyn and J. Ryckebusch, Phys. Rev. C 87, 064608 (2013). Optical potentials of the ROMEA model: Cooper et al., Phys. Rev. C 80, 034605 (2009).
- Deuteron observables from the density matrix: S. Jeschonnek, Phys. Rev. C 80, 054001 (2009). Light-front deuteron densities: Weiss and Cosyn (Phys. Rev. C, 2020).
- Deuteron GPDs and diDVCS: W. Cosyn and B. Pire, Phys. Rev. D (2018). The energy-momentum tensor convolution: Freese and Miller, Phys. Rev. D 103.

The parametrizations and codes of other authors that are used (Alekhin, Christy-Bosted, CTEQ, GRSV, ...) have their own references in
[THIRD_PARTY.md](THIRD_PARTY.md) and in the class descriptions.

## License

nucqcd is free software, licensed under the GNU General Public License, version 3 or any later version
(GPL-3.0-or-later), see [LICENSE](LICENSE). Some code and data in the repository come from other authors under
other terms or under terms that are not known; they are listed in [THIRD_PARTY.md](THIRD_PARTY.md) and are not covered by
this statement.
