/*
 * Deuteron_Parametrizations.cpp
 * Deuteron::Wavefunction: the CD-Bonn, Paris, AV18, Gross and test wave function parametrizations
 * Part of the implementation of the class(es) of Deuteron.cpp, split from it in 2026-11 (the functions were moved verbatim).
 */

#include <Tools/WaveFunctions/Deuteron.hpp>
#include <Tools/Core/ErrorMessage.hpp>
#include <Tools/WaveFunctions/YukawaWavefunction.hpp>
#include <Tools/WaveFunctions/GrossWavefunction.hpp>
#include <Tools/WaveFunctions/CstWavefunction.hpp>
#include <Tools/WaveFunctions/InterpolatingWavefunction.hpp>
#include <cstring>
#include <iostream>
#include <cassert>
#include <Tools/Core/Vector3.hpp>
#include <Tools/Core/LorentzVector.hpp>
#include <Tools/Core/Rotation.hpp>
#include <Tools/Core/constants.hpp>
#include <Tools/Core/StringUtil.hpp>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include <cmath>
#include <cstdlib>
namespace nucqcd {
using std::cout; using std::cerr; using std::strcmp;
using std::complex;

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateCDBonnWavefunction()
{
  // Non-relativistic deuteron wavefunction generated with the CD-Bonn potential.
  // For more info see PRC63(2001)024001.

  Wavefunction *wf = new Wavefunction("CDBonn");

  wf->fRelativistic = false;
  wf->yukawa = true;

  static double c[11] = { +.88472985e+0,
			  -.26408759e+0,
			  -.44114404e-1,
			  -.14397512e+2,
			  +.85591256e+2,
			  -.31876761e+3,
			  +.70336701e+3,
			  -.90049586e+3,
			  +.66145441e+3,
			  -.25958894e+3,
			  0. };
  static double d[11] = { +.22623762e-1,
			  -.50471056e+0,
			  +.56278897e+0,
			  -.16079764e+2,
			  +.11126803e+3,
			  -.44667490e+3,
			  +.10985907e+4,
			  -.16114995e+4,
			  0., 0., 0.};
  
  wf->fImplementation = new YukawaWavefunction(11,.2315380,.9,c,d);

  return wf;  
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateCDBonn87Wavefunction()
{
//  R. Machleidt, K. Holinde, C. Elster, 
//  Phys. Rept. 149 (1987) 1-89. See pages 64-68.

  Wavefunction *wf = new Wavefunction("CDBonn87");

  wf->fRelativistic = false;
  wf->yukawa = true;

  static double c[11] = { +0.90457337E+00,
			  -0.35058661E+00,
			  -0.17635927E+00,
			  -0.10418261E+02,
			  +0.45089439E+02,
			  -0.14861947E+03,
			  +0.31779642E+03,
			  -0.37496518E+03,
			  +0.22560032E+03,
			  -0.54858290E+02,
			  0. };
  static double d[11] = { +0.24133026E-01,
			  -0.64430531E+00,
			  + 0.51093352E+00,
			  -0.54419065E+01,
			  +0.15872034E+02,
			  -0.14742981E+02,
			  +0.44956539E+01,
			  -0.71152863E-01,
			  0., 0., 0.};
  
  wf->fImplementation = new YukawaWavefunction(11,0.231609,.9,c,d);

  return wf;  
}
//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateParisWavefunction()
{
  // Non-relativistic deuteron wavefunction generated with the Paris potential.
  // For more info see PLB101(1981)139 and PRC21(1980)861.

  Wavefunction *wf = new Wavefunction("Paris");
  wf->fRelativistic = false;
  wf->yukawa = true;
  
  static double c[13] = { +.88688076e-0,
			  -.34717093e+0,
			  -.30502380e+1,
			  +.56207766e+2,
			  -.74957334e+3,
			  +.53365279e+4,
			  -.22706863e+5,
			  +.60434469e+5,
			  -.10292058e+6,
			  +.11223357e+6,
			  -.75925226e+5,
			  +.29059715e+5,
			  0. };
  static double d[13] = { +.23135193e-1,
			  -.85604572e+0,
			  +.56068193e+1,
			  -.69462922e+2,
			  +.41631118e+3,
			  -.12546621e+4,
			  +.12387830e+4,
			  +.33739172e+4,
			  -.13041151e+5,
			  +.19512524e+5,
			  0., 0., 0.};
  
  wf->fImplementation = new YukawaWavefunction(13,.23162461,1.,c,d);

  return wf;  
}
//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateAV18Wavefunction()
{
  // Non-relativistic deuteron wavefunction generated with the AV18 potential.

  Wavefunction *wf = new Wavefunction("AV18");

  wf->fRelativistic = false;
  wf->yukawa = true;
  
  static double c[12] = { 0.706699E+00/std::sqrt(2./nucqcd::pi),
			  -0.169743E+00/std::sqrt(2./nucqcd::pi),
			  0.112368E+01/std::sqrt(2./nucqcd::pi),
			  -0.852995E+01/std::sqrt(2./nucqcd::pi),
			  0.195033E+02/std::sqrt(2./nucqcd::pi),
			  -0.757831E+02/std::sqrt(2./nucqcd::pi),
			  0.283739E+03/std::sqrt(2./nucqcd::pi),
			  -0.694734E+03/std::sqrt(2./nucqcd::pi),
			  0.885257E+03/std::sqrt(2./nucqcd::pi),
			  -0.720739E+03/std::sqrt(2./nucqcd::pi),
			  0.412969E+03/std::sqrt(2./nucqcd::pi),
			  -0.103336E+03/std::sqrt(2./nucqcd::pi)};
  static double d[12] = { 0.176655E-01/std::sqrt(2./nucqcd::pi),
			  -0.124551E+00/std::sqrt(2./nucqcd::pi),
			  -0.108815E+01/std::sqrt(2./nucqcd::pi),
			  0.384848E+01/std::sqrt(2./nucqcd::pi),
			  -0.852442E+01/std::sqrt(2./nucqcd::pi),
			  0.209435E+02/std::sqrt(2./nucqcd::pi),
			  -0.490728E+02/std::sqrt(2./nucqcd::pi),
			  0.577382E+02/std::sqrt(2./nucqcd::pi),
			  -0.127114E+01/std::sqrt(2./nucqcd::pi),
			  -0.628361E+02/std::sqrt(2./nucqcd::pi),
			  0.581016E+02/std::sqrt(2./nucqcd::pi),
			  -0.177062E+02/std::sqrt(2./nucqcd::pi)};
			  
  static double m[12] = { 0.2316,
			  1.0,
			  1.5,
			  2.0,
			  2.5,
			  3.5,
			  4.5,
			  5.5,
			  6.5,
			  8.0,
			  9.5,
			  11.0};
  
  wf->fImplementation = new YukawaWavefunction(12,c,d,m);

  return wf;  
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateAV18bWavefunction()
{
  // Non-relativistic deuteron wavefunction generated with the AV1b8 potential.

  Wavefunction *wf = new Wavefunction("AV18b");

  wf->fRelativistic = false;
  wf->yukawa = true;
  
  static double c[12] = { 0.105252223e+02/(4.*nucqcd::pi),
			  0.124352529e+02/(4.*nucqcd::pi),
			  -0.687541641e+02/(4.*nucqcd::pi),
			  0.239111042e+03/(4.*nucqcd::pi),
			  -0.441014422e+03/(4.*nucqcd::pi),
			  0.300140328e+03/(4.*nucqcd::pi),
			  -0.230639939e+03/(4.*nucqcd::pi),
			  0.409671540e+03/(4.*nucqcd::pi),
			  -0.733453611e+03/(4.*nucqcd::pi),
			  0.123506081e+04/(4.*nucqcd::pi),
			  -0.120520606e+04/(4.*nucqcd::pi),0.};
  static double d[12] = { 0.280995496e+00/(4.*nucqcd::pi),
			  0.334117629e-01/(4.*nucqcd::pi),
			  -0.727192237e+00/(4.*nucqcd::pi),
			  -0.302809607e+01/(4.*nucqcd::pi),
			  -0.903824982e+01/(4.*nucqcd::pi),
			  0.496045967e+01/(4.*nucqcd::pi),
			  -0.271985613e+02/(4.*nucqcd::pi),
			  0.125334598e+03/(4.*nucqcd::pi),
			  -0.346742235e+03/(4.*nucqcd::pi),0.,0.,0.};
			  
  static double m[12] = {0.232500e+00,
			 0.500000e+00,
			 0.800000e+00,
			 0.120000e+01,
			 0.160000e+01,
			 0.200000e+01,
			 0.400000e+01,
			 0.600000e+01,
			 0.100000e+02,
			 0.140000e+02,
			 0.180000e+02,
			 0.220000e+02};
  
  wf->fImplementation = new YukawaWavefunction(12,c,d,m);

  return wf;  
}
//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateGrossIIbWavefunction()
{
  // Relativistic deuteron wavefunction generated with OBE model.
  // Model IIb from Gross et al., PRC 45(1992)2094.
  // Parameters from J.W. Van Orden (email February,5 2009)
  
  Wavefunction *wf = new Wavefunction("GrossIIb");

  wf->fRelativistic = true;

  static double alpha[3] = { 45.702,   // L=0
			     138.0,    // L=1
			     45.702 }; // L=2

  static double par[4*12] = { +1.234739094966355e+01, // L=0
			      -9.791825483944739e-01,
			      -1.331496538056728e+01,
			      +2.035989847774199e+01,
			      -5.498836869256259e+01,
			      -3.352082107736260e+01,
			      +1.428164210651713e+01,
			      +4.586138938279015e+01,
			      +5.365661937998652e+01,
			      +4.425711958893110e+01,
			      +2.710010081195388e+01,
			      +1.035634235843613e+01,
			      +3.044454986909504e-01, // L=2
			      -2.283891432756719e+00,
			      -1.255358797238707e+01,
			      +4.754848431159639e+00,
			      +3.447858734346326e+00,
			      +1.063375115847049e+00,
			      -7.154490446866921e-03,
			      -2.600002172348260e-01,
			      -2.119574479663605e-01,
			      -1.117025885337745e-01,
			      -4.100604363231088e-02,
			      -8.544248703450209e-03,
			      +3.586491947965324e-02, // L=1 triplet
			      -1.119415185418387e+00,
			      +1.241002812912811e+00,
			      +3.010547062642895e+01,
			      -5.392128643947384e+01,
			      -2.968692230392706e+01,
			      +2.391384855293073e+01,
			      +5.341402580624263e+01,
			      +5.342806472289331e+01,
			      +3.719349628437146e+01,
			      +1.845155663025572e+01,
			      +5.341935033039075e+00,
			      +9.015742962943808e-03, // L=1 singlet
			      -5.622985139281625e-01,
			      +5.907329424032518e+00,
			      -1.884995361121991e+01,
			      +7.362525765548103e+00,
			      +1.352404338899928e+01,
			      +7.268503404936552e+00,
			      +5.589065626656743e-01,
			      -2.629918666125826e+00,
			      -2.818935581112417e+00,
			      -1.678734932366940e+00,
			      -5.386768666258961e-01 };

  wf->fImplementation = new GrossWavefunction(12,alpha,138.,
				      par,par+12,par+(2*12),par+(3*12));

  return wf;
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateGrossL4Wavefunction()
{
  // Relativistic deuteron wavefunction generated with OBE model.
  // Model with #lambda=.4 from Buck & Gross, PRD 20(1979)2361.
    
  Wavefunction *wf = new Wavefunction("GrossL4");

  wf->fRelativistic = true;
  wf->yukawa = false;
  
  static double alpha[3] = { 45.702,   // L=0
			     138.0,    // L=1
			     45.702 }; // L=2

  static double par[4*8] = { +.40627e+0*std::sqrt(1e3), // L=0
			     -.48817e-1*std::sqrt(1e3),
			     -.14180e+0*std::sqrt(1e3),
			     -.24136e+1*std::sqrt(1e3),
			     +.59324e+1*std::sqrt(1e3),
			     -.13507e+2*std::sqrt(1e3),
			     +.19513e+2*std::sqrt(1e3),
			     -.12367e+2*std::sqrt(1e3),
			     +.10589e-1*std::sqrt(1e3), // L=2
			     -.70546e-1*std::sqrt(1e3),
			     -.84650e+0*std::sqrt(1e3),
			     +.35455e+1*std::sqrt(1e3),
			     -.13965e+2*std::sqrt(1e3),
			     +.29006e+2*std::sqrt(1e3),
			     -.20446e+2*std::sqrt(1e3),
			     -.21302e+2*std::sqrt(1e3),
			     +.75280e-3*std::sqrt(1e3), // L=1 triplet
			     +.10957e+0*std::sqrt(1e3),
			     -.55089e+0*std::sqrt(1e3),
			     +.41630e+1*std::sqrt(1e3),
			     -.16092e+2*std::sqrt(1e3),
			     +.34651e+2*std::sqrt(1e3),
			     -.45555e+2*std::sqrt(1e3),
			     +.34221e+2*std::sqrt(1e3),
			     +.41566e-3*std::sqrt(1e3), // L=1 singlet
			     +.61962e-1*std::sqrt(1e3),
			     -.60043e+0*std::sqrt(1e3),
			     +.48688e+1*std::sqrt(1e3),
			     -.23789e+2*std::sqrt(1e3),
			     +.69093e+2*std::sqrt(1e3),
			     -.12215e+3*std::sqrt(1e3),
			     +.12828e+3*std::sqrt(1e3) };

  wf->fImplementation = new GrossWavefunction(8,alpha,138.,
				      par,par+8,par+(2*8),par+(3*8));

  return wf;
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateGrossWJC1Wavefunction()
{
  // Relativistic deuteron wavefunction generated with OBE model.
  // Model WJC-1 from Gross and Stadler, arXiv:1007.0778.
  
  // References for the parameters used in this function are to arXiv:1007.0778.
  Wavefunction *wf = new Wavefunction("GrossWJC1");

  wf->fRelativistic = true;
  wf->yukawa = false;
    
  // Table VII
  static int order[4] = { 17,   // u
			  16,   // w
			  12,   // v_t
			  12 }; // v_s
  
  // (3.44) for u and w,  m_{s0} in Table V for v_s and v_t
  static double leadingMass[4] = { 45.7159, // u
				   45.7159, // w
				   488.,    // v_t
				   633. };  // v_s

  // Table VII
  static double stepMass[4] = { 75.00,    // u
				80.00,    // w
				109.09,   // v_t
				109.09 }; // v_s

  // Table VII
  static double tailMass[4] = { 2000.,   // u
				2000.,   // w
				2000.,   // v_t
				2000. }; // v_s
  
  // Text below (3.45)
  static int exponent[4] = { 2,   // u
			     3,   // w
			     2,   // v_t
			     2 }; // v_s

  // Table VII
  static double par[57] = { 134.963 *sqrt(1.e-9),    // u
			    52.871 *sqrt(1.e-9),
			    -217.709 *sqrt(1.e-9),
			    1876.699 *sqrt(1.e-9),
			    -11369.449 *sqrt(1.e-9),
			    49427.176 *sqrt(1.e-9),
			    -156695.247 *sqrt(1.e-9),
			    369322.468 *sqrt(1.e-9),
			    -655367.189 *sqrt(1.e-9),
			    879178.453 *sqrt(1.e-9),
			    -887103.150 *sqrt(1.e-9),
			    662786.733 *sqrt(1.e-9),
			    -355720.583 *sqrt(1.e-9),
			    129738.381 *sqrt(1.e-9),
			    -28805.739 *sqrt(1.e-9),
			    2939.797 *sqrt(1.e-9),
			    -125.e-6 *sqrt(1.e-9),
			    23.813 *sqrt(1.e-9),     // w
			    32.709 *sqrt(1.e-9),
			    -111.381 *sqrt(1.e-9),
			    844.861 *sqrt(1.e-9),
			    -4376.965 *sqrt(1.e-9),
			    16489.297 *sqrt(1.e-9),
			    -45122.587 *sqrt(1.e-9),
			    91061.493 *sqrt(1.e-9),
			    -136672.748 *sqrt(1.e-9),
			    152411.033 *sqrt(1.e-9),
			    -124633.670 *sqrt(1.e-9),
			    72617.712 *sqrt(1.e-9),
			    -28549.974 *sqrt(1.e-9),
			    6790.953 *sqrt(1.e-9),
			    -738.436 *sqrt(1.e-9),
			    -100.e-6 *sqrt(1.e-9),
			    -27.120 *sqrt(1.e-9),    // v_t
			    233.155 *sqrt(1.e-9),
			    -998.893 *sqrt(1.e-9),
			    2679.013 *sqrt(1.e-9),
			    -4894.348 *sqrt(1.e-9),
			    6277.553 *sqrt(1.e-9),
			    -5674.481 *sqrt(1.e-9),
			    3550.952 *sqrt(1.e-9),
			    -1467.429 *sqrt(1.e-9),
			    360.796 *sqrt(1.e-9),
			    -40.010 *sqrt(1.e-9),
			    498.e-7 *sqrt(1.e-9),
			    -78.763 *sqrt(1.e-9),    // v_s
			    688.895 *sqrt(1.e-9),
			    -2910.298 *sqrt(1.e-9),
			    7690.084 *sqrt(1.e-9),
			    -13861.596 *sqrt(1.e-9),
			    17571.825 *sqrt(1.e-9),
			    -15720.926 *sqrt(1.e-9),
			    9747.293 *sqrt(1.e-9),
			    -3994.747 *sqrt(1.e-9),
			    975.086 *sqrt(1.e-9),
			    -107.489 *sqrt(1.e-9),
			    -394.e-7 *sqrt(1.e-9) };
  
  wf->fImplementation = new CstWavefunction(order,leadingMass,stepMass,tailMass,exponent,
				    par,par+17,par+33,par+45);

  return wf;
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateGrossWJC2Wavefunction()
{
  // Relativistic deuteron wavefunction generated with OBE model.
  // Model WJC-2 from Gross and Stadler, arXiv:1007.0778.
  
  // References for the parameters used in this function are to arXiv:1007.0778.
  Wavefunction *wf = new Wavefunction("GrossWJC2");

  wf->fRelativistic = true;
  wf->yukawa = false;
  
  // Table VIII
  static int order[4] = { 30,   // u
			  18,   // w
			  21,   // v_t
			  18 }; // v_s
  
  // (3.44) for u and w,  m_{s0} in Table VI for v_s and v_t
  static double leadingMass[4] = { 45.7159, // u
				   45.7159, // w
				   551.,    // v_t
				   977. };  // v_s

  // Table VIII
  static double stepMass[4] = { 344.83,  // u
				70.59,   // w
				60.00,   // v_t
				70.59 }; // v_s

  // Table VIII
  static double tailMass[4] = { 11000.,  // u
				2000.,   // w
				2000.,   // v_t
				2000. }; // v_s
  
  // Text below (3.45)
  static int exponent[4] = { 2,   // u
			     3,   // w
			     2,   // v_t
			     2 }; // v_s

  // Table VIII
  static double par[87] = { 181.569 *sqrt(1.e-9),  // u
			    -0.817 *sqrt(1.e-9),
			    11.779 *sqrt(1.e-9),
			    -64.782 *sqrt(1.e-9),
			    247.517 *sqrt(1.e-9),
			    -772.915 *sqrt(1.e-9),
			    1948.950 *sqrt(1.e-9),
			    -3813.276 *sqrt(1.e-9),
			    5397.722 *sqrt(1.e-9),
			    -4637.491 *sqrt(1.e-9),
			    533.832 *sqrt(1.e-9),
			    3806.187 *sqrt(1.e-9),
			    -3119.875 *sqrt(1.e-9),
			    -2058.321 *sqrt(1.e-9),
			    3773.554 *sqrt(1.e-9),
			    1092.507 *sqrt(1.e-9),
			    -3919.342 *sqrt(1.e-9),
			    -736.912 *sqrt(1.e-9),
			    4018.336 *sqrt(1.e-9),
			    612.635 *sqrt(1.e-9),
			    -4213.343 *sqrt(1.e-9),
			    -260.753 *sqrt(1.e-9),
			    4581.603 *sqrt(1.e-9),
			    -1171.113 *sqrt(1.e-9),
			    -4559.802 *sqrt(1.e-9),
			    5566.714 *sqrt(1.e-9),
			    -2984.961 *sqrt(1.e-9),
			    814.407 *sqrt(1.e-9),
			    -92.509 *sqrt(1.e-9),
			    -118.e-11 *sqrt(1.e-9),
			    19.228 *sqrt(1.e-9),      // w
			    30.600 *sqrt(1.e-9),
			    -107.606 *sqrt(1.e-9),
			    897.969 *sqrt(1.e-9),
			    -5434.481 *sqrt(1.e-9),
			    25662.551 *sqrt(1.e-9),
			    -93771.705 *sqrt(1.e-9),
			    265664.025 *sqrt(1.e-9),
			    -582644.240 *sqrt(1.e-9),
			    986160.259 *sqrt(1.e-9),
			    -1280768.137 *sqrt(1.e-9),
			    1262888.436 *sqrt(1.e-9),
			    -927821.391 *sqrt(1.e-9),
			    491712.394 *sqrt(1.e-9),
			    -177560.697 *sqrt(1.e-9),
			    39095.262 *sqrt(1.e-9),
			    -3959.947 *sqrt(1.e-9),
			    -172.e-6 *sqrt(1.e-9),
			    33002.947 *sqrt(1.e-9),     // v_t
			    -580810.178 *sqrt(1.e-9),
			    4678729.666 *sqrt(1.e-9),
			    -22669425.846 *sqrt(1.e-9),
			    72755203.760 *sqrt(1.e-9),
			    -159377601.760 *sqrt(1.e-9),
			    232305154.041 *sqrt(1.e-9),
			    -193963168.786 *sqrt(1.e-9),
			    15154785.470 *sqrt(1.e-9),
			    160238368.984 *sqrt(1.e-9),
			    -139567635.494 *sqrt(1.e-9),
			    -52643827.848 *sqrt(1.e-9),
			    170318699.570 *sqrt(1.e-9),
			    -69098137.722 *sqrt(1.e-9),
			    -117233319.092 *sqrt(1.e-9),
			    192985378.690 *sqrt(1.e-9),
			    -138452165.069 *sqrt(1.e-9),
			    56855870.564 *sqrt(1.e-9),
			    -13049893.573 *sqrt(1.e-9),
			    1310791.818 *sqrt(1.e-9),
			    514.e-7 *sqrt(1.e-9),
			    -74492.403 *sqrt(1.e-9),    // v_s
			    1001357.141 *sqrt(1.e-9),
			    -6147239.139 *sqrt(1.e-9),
			    22510592.546 *sqrt(1.e-9),
			    -53617329.732 *sqrt(1.e-9),
			    83750225.006 *sqrt(1.e-9),
			    -77842609.919 *sqrt(1.e-9),
			    20071103.929 *sqrt(1.e-9),
			    48069105.480 *sqrt(1.e-9),
			    -61037252.628 *sqrt(1.e-9),
			    8837981.631 *sqrt(1.e-9),
			    50533251.186 *sqrt(1.e-9),
			    -65739754.705 *sqrt(1.e-9),
			    43130588.287 *sqrt(1.e-9),
			    -16799889.802 *sqrt(1.e-9),
			    3717624.361 *sqrt(1.e-9),
			    -363261.256 *sqrt(1.e-9),
			    -110.e-6 *sqrt(1.e-9) };
  
  wf->fImplementation = new CstWavefunction(order,leadingMass,stepMass,tailMass,exponent,
				    par,par+30,par+48,par+69);

  return wf;
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateTestWavefunction()
{
  // Dummy wavefunction:
  // * r-space: exp(r)*r
  // * p-space: gaussian

  Wavefunction *wf = new Wavefunction("Test");

  wf->fRelativistic = false;
  wf->yukawa = false;
    
  InterpolatingWavefunction *implementation = new InterpolatingWavefunction;

  double x,q;
  for(int i=0; i<101; ++i) {
    q = i*.05;
    x = std::exp(-q)*q;
    implementation->AddUr(q,x);
    implementation->AddWr(q,x);
  }
  for(int i=0; i<101; ++i) {
    q = i*5.;
    const double arg = q/200.; // a Gaussian of width 200 MeV (as TMath::Gaus(q,0,200.))
    x = std::exp(-0.5*arg*arg);
    implementation->AddUp(q,x);
    implementation->AddWp(q,x);
  }

  wf->fImplementation = implementation;
  
  return wf;
}


}  // namespace nucqcd
