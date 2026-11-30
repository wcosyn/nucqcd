# nucqcd

Code for high-energy reactions on nuclei (JLab to EIC energies), used to study QCD and the strong
force in nuclei. Formerly known as `physics-code`; see [docs/HISTORY.md](docs/HISTORY.md).

Short version for now...

The manual subfolder has a tex file manual.tex with some info.

This repository contains 5 libraries, each in its subfolder
- Integrator has several integration routines (3rd party)
- Tools (target MePhys) contains a lot of standard physics and math things, split into the libraries Core, Kinematics, WaveFunctions and StructureFunctions
- Glauber has all the glauber code and mean-field nucleus stuff
- Knockout has quasi-elastic models
- DIS has deep-inelastic models

progs subfolder contains a lot of executables, both for testing and used for calculations (documenting in progress)

## License

nucqcd is free software, licensed under the GNU General Public License, version 3 or any later version
(GPL-3.0-or-later), see [LICENSE](LICENSE). Some code and data in the repository come from other authors under
other terms or under terms that are not known; they are listed in [THIRD_PARTY.md](THIRD_PARTY.md) and are not covered by
this statement. If you use this code for a publication, please cite the papers that describe the model you use (the
references are in the class descriptions).
