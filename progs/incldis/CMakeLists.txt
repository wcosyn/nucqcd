# F2D and Azz with FSI (3 resonance regions / uniform / Gaussian parametrizations)
nucqcd_add_programs(LINK DIS MePhys PROGRAMS
  disincres
  f2n
  disuniform
  disincGauss
  Azzres
  Azzuniform
  increstest              # resonance model with Resonance objects (InclusiveCrossRes), two resonances
  threeres)               # idem, three resonances with random coefficients
