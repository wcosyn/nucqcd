# libDIS: inclusive and tagged DIS on the deuteron and He3, polarized deuteron, resonances.
nucqcd_add_library(DIS
  SOURCES
    InclusiveCross.cpp
    InclusiveCross_Off.cpp
    InclusiveCross_Variants.cpp
    DeuteronCross.cpp
    Resonance.cpp
    InclusiveCrossRes.cpp
    He3Cross.cpp
    Poldeut.cpp
    Deut_Conv_EMTLF.cpp
  LINK Knockout ToolsStructureFunctions Integrator cuba)

add_subdirectory(evolution)
