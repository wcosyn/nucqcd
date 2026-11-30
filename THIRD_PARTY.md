# Licensing and third-party code

nucqcd's own code is licensed under the **GNU General Public License, version 3 or (at your option) any later
version** (GPL-3.0-or-later), see [LICENSE](LICENSE). Copyright (C) 2012-2026 Wim Cosyn and the contributors named in
[docs/HISTORY.md](docs/HISTORY.md).

This file lists what is **not** simply covered by that statement: code and data that came from elsewhere. It is
a record of what is known, written by the author and not by a lawyer; where the terms are not known it says so.
Files are listed by path; "terms" is what we know about the permission to use and redistribute them.

## 1. Contributors' code, included without explicit confirmation

The code below was written by colleagues and friends of the author and has been part of the project for years. None of
them has been asked for, or has given, an explicit statement about the license; the author does not expect them
to object, and the code is included under GPL-3.0-or-later in that expectation. In return the authorship is shown: in
the files themselves (`@author` lines or a header comment), here and in [docs/HISTORY.md](docs/HISTORY.md). If any of
them wishes otherwise (another attribution, another license for their part, or removal), they should contact the author.

| Code | Where | Written by |
|---|---|---|
| `numint`, the integration routines | `Integrator/numint/` (Camille Colle later updated it) | Klaas Vantournhout (Ghent University 2004-2009, GSI Helmholtzzentrum), named in the file headers |
| QCD evolution | `DIS/evolution/` (Fortran 90) | Adam Freese, named in a header comment of each file |
| SCX grids, 2-nucleon knockout / pair c.m. momentum programs | `progs/2bodymom`, `progs/attic/camille`, `Glauber/ClassGridThick_SCX.*` (all of it) | Camille Colle (2013-2016), named in each source file |
| Weak (neutrino) quasi-elastic knockout, MINERvA and MiniBooNE comparisons | `Knockout/WeakQE*`, `progs/neutrinoQE` | Philip Hacker (2016-11 to 2017-01, written under the author's mentoring; no longer in the field), named in the `WeakQE*` files |

Alan Sosa's work (2024) is not in master (tag `archive/Alan`).

## 2. Code derived from ROOT (LGPL-2.1-or-later)

`Tools/Core/Vector3.{hpp,cpp}` (`Vector2`, `Vector3`), `LorentzVector.{hpp,cpp}`, `Rotation.{hpp,cpp}` (`Rotation`,
`LorentzRotation`) follow ROOT's `TVector2`, `TVector3`, `TLorentzVector`, `TRotation` and `TLorentzRotation` (same
interface and formulas, bitwise the same results), and `solve_3x3` in `Tools/Core/MathUtil.{hpp,cpp}` follows the
algorithm of ROOT's `TDecompLU`. ROOT's headers say "Copyright (C) 1995-2000, Rene Brun and Fons Rademakers. All rights
reserved", with the authors Pasha Murat and Peter Malzacher (vectors, `TLorentzVector`, rotations; Malzacher alone for
`TRotation` and `TLorentzRotation`) and Fons Rademakers and Eddy Offermann (`TDecompLU`); ROOT's `LICENSE` file gives the LGPL,
version 2.1 or (at your option) any later version. This can be combined with GPL-3.0-or-later. Each of these files starts with
a notice that names the ROOT classes, their authors and the license (checked against the headers and `LICENSE` of ROOT 6.40).

## 3. Code and data from other people, terms unknown

These were passed on to the author, or taken from the authors' pages, at a time when codes were shared freely and no
license was given or asked for. **They carry no license in this repository, and nucqcd's GPL-3.0-or-later statement does not
apply to them.** We cannot grant any rights to them. They are included because the calculations of this project
depend on them; anyone who redistributes the repository should be aware of this, and any of them can be removed (see the
ROADMAP, step 6, "Can the bundled Fortran parametrizations be replaced by LHAPDF sets?": the numbers cannot be reproduced
by another set).

| Path | What | Origin (as far as known) |
|---|---|---|
| `Tools/WaveFunctions/getwavemod_tm.f`, `clebsch.f`, `spline.f`, `share/he3/` | He3 wave function code and its Faddeev wave function files | Bochum group (German comments); received through Misak Sargsian |
| `Tools/StructureFunctions/alekhin.f`, `share/alekhin/` | ABKM09 structure function grid and its access code | S. Alekhin et al., Phys. Rev. D81, 014032 |
| `Tools/StructureFunctions/cteq.f` | CTEQ3M F2 (and dead code: Bodek-Ritchie, a W-threshold F2) | W.-K. Tung and others, CTEQ collaboration |
| `Tools/StructureFunctions/hmrs-b.f` | HMRS-B parametrization, with F1 added by S. Kumano (2015) | Harriman, Martin, Roberts, Stirling |
| `Tools/StructureFunctions/grsv2000pdf_g1.f`, `share/grsv/` | GRSV2000 polarized parton densities | M. Gluck, E. Reya, M. Stratmann, W. Vogelsang, Phys. Rev. D63, 094005 |
| `Tools/StructureFunctions/R199x.f` | R1990 (and R1998) parametrization of R = sigma_L / sigma_T | L. W. Whitlow et al., Phys. Lett. B250 (1990) (R1990; R1998 is the later update) |
| `Tools/StructureFunctions/F1F209_test.f` | Christy-Bosted fits of inclusive electron scattering | M. E. Christy and P. E. Bosted, Phys. Rev. C77, 065206 (2008) and C81, 055213 (2010) |
| `Glauber/global2009.f` | GLOBAL, Dirac optical potentials for elastic proton scattering | S. Hama, E. D. Cooper, B. C. Clark, R. L. Mercer (Ohio State University) |
| `docs/reference-code/nn_amplitudes/` | NN amplitude code (`bystricky.f`, `fpn_chex.f`) and tables | a variety of sources, no longer recorded |
| `share/input/` (mean-field radial wave functions `*.radial*.bound`, `ampl.txt`, `*.inp`, `pipp_*`, `cqsm/`, `qmc/`), `share/nuclei/`, `share/expdata/` (DEEPS, BONuS data) | input data | a variety of sources in the physics community (publications, colleagues, collaborations), mostly no longer recorded and not recoverable; terms unknown. The correlation grids `CorrGrid.*` and the GPD grids `share/gpd_deutgrids/` are computed with this code |

## 4. Parametrizations coded from publications

The deuteron wave functions (CD-Bonn, Paris, AV18, Gross, Nijmegen), the nucleon form factors and other
parametrizations were typed in or transcribed from the cited papers (the references are in the class descriptions).
Where a table was copied from someone's code rather than from the paper, see section 3.

## 5. Not in the repository: downloaded at configure time

| Code | Used for | License |
|---|---|---|
| Cuba 4.2.1 (T. Hahn) | `numint::cube` for the Cuba methods, with `cmake/patches/cuba-4.2.1-nucqcd.patch` | LGPL-3.0 |
| cubature 1.0.4 (S. G. Johnson) | `numint::cube_adaptive`, compiled into `libIntegrator` | GPL-2.0-or-later |
| Minuit2 (standalone, from ROOT, GooFit/Minuit2) | the fit programs | LGPL-2.1-or-later (as ROOT; to confirm) |
| Catch2 v3 | the test suite | BSL-1.0 |

## 6. Linked dependencies, not part of the repository

GSL (GPL-3.0-or-later), LHAPDF (GPL-3.0-or-later) and PARTONS with its own dependencies (GPL-3.0; optional) are linked
by the libraries and programs that use them; binaries that link them are therefore under the GPL, which is why
GPL-3.0-or-later was chosen for nucqcd's own code. ROOT (LGPL-2.1-or-later) is only used by the test `unit_vectors`.
