#include <DIS/Poldeut.hpp>
#include <Tools/Core/FourVector.hpp>
#include <Tools/StructureFunctions/NuclStructure.hpp>
#include <Tools/StructureFunctions/NucleonStructure.hpp>
#include <Tools/Core/Vector3.hpp>
#include <cassert>
#include <Tools/WaveFunctions/Deuteron.hpp>
#include <Tools/Core/constants.hpp>

namespace nucqcd {


using namespace std;

Poldeut::Poldeut(std::string wf_name, std::string struc_name):
strucname(struc_name),
wfname(wf_name),
s_wave(1),
d_wave(1)
{
  wfref = Deuteron::Wavefunction::CreateWavefunction(wfname);
  for(int i=0;i<=1200;i++){
    wf.AddUp(i,wfref->GetUp(i));
    wf.AddWp(i,wfref->GetWp(i));
  }

  
  
}


Poldeut::~Poldeut(){
  delete wfref;
}

Poldeut::Poldeut(const Poldeut& rhs){
  strucname=rhs.strucname;
  wfname=rhs.wfname;
  wfref = Deuteron::Wavefunction::CreateWavefunction(wfname);
  wf=rhs.wf;
  s_wave=rhs.s_wave;
  d_wave=rhs.d_wave;

}


Poldeut& Poldeut::operator=(const Poldeut& rhs){
  if(this!=&rhs) { // avoid self-assignment
    strucname=rhs.strucname;
    wfname=rhs.wfname;
    delete wfref;
    wfref = Deuteron::Wavefunction::CreateWavefunction(wfname);
    wf=rhs.wf;
    s_wave=rhs.s_wave;
    d_wave=rhs.d_wave;
  }
  return *this;

}


double Poldeut::calc_dsigma_unpol(const double x, const double Q2, const double s, const double alpha_p, const double tprime, bool proton){
  double pt2=1./4.*alpha_p*(2.-alpha_p)*nucqcd::mass_d*nucqcd::mass_d-nucqcd::mass_nucleon*nucqcd::mass_nucleon-alpha_p*tprime/2.;

  double k_perp=-sqrt(pt2);  //minus sign!!
  double Ek = sqrt((nucqcd::mass_nucleon*nucqcd::mass_nucleon+k_perp*k_perp)/alpha_p/(2.-alpha_p));
  double kfz=(alpha_p-1.)*Ek;
  double knorm = sqrt(kfz*kfz+k_perp*k_perp);
  double thetak = atan2(k_perp,kfz);
  double k_plus = Ek+kfz;

  
  double y=Q2/x*2./(s-nucqcd::mass_d*nucqcd::mass_d);
  double gamma_d = x*x*nucqcd::mass_d*nucqcd::mass_d/(Q2);
  double epsilon=(1.-y-pow(gamma_d*y/2.,2.))/(1.-y+y*y/2.+pow(gamma_d*y/2.,2.));
  double gamma_n = pow(2.*x/(2.-alpha_p)*nucqcd::mass_nucleon,2.)/Q2;
  //cout << y << " " << gamma_d << " " << gamma_n << " " << epsilon << endl; 

  double U=getU(knorm);
  double W=getW(knorm);
  NucleonStructure nucl(strucname);
  double F1=0.,F2=0;
  nucl.getF_xQ(F1,F2,proton,x/(2.-alpha_p),Q2);

  double dens=Ek*(U*U+W*W)/(2.-alpha_p)/4./PI;
  
  
  double F1d = 2.*pow(2.*PI,3.)*2.*dens/(2.-alpha_p)*F1;
  double F2d = 2.*pow(2.*PI,3.)*dens*F2;

  double strucunpol2 = 2.*F1d+epsilon*((1+gamma_d*gamma_d)*F2d/x*2.-2.*F1d);

  double strucunpol = 2.*pow(2.*PI,3.)*2.*dens/(2.-alpha_p)*(2.*F1+epsilon*((1+gamma_n*gamma_n)/x*(2.-alpha_p)*F2-2.*F1));
  cout << sqrt(pt2) << " " << dens << " " << strucunpol << " " << strucunpol2 << " " << nucqcd::alpha_em*nucqcd::alpha_em/4./pow(2.*PI,2.)*y*y/Q2/Q2/(1.-epsilon) << " "; //Mev^-2, Mev^-2, Mev^-4
  double dsigma = strucunpol*nucqcd::alpha_em*nucqcd::alpha_em/4./pow(2.*PI,2.)*y*y/Q2/Q2/(1.-epsilon);  //MeV-6
  return dsigma*nucqcd::hbarc*nucqcd::hbarc*1.E19;  //nb/GeV^-4

}




void Poldeut::Tensor_Compare_nonrel(double &lfratio, double &nrratio, double alpha_p, double pt){
  double Ek_sq = (nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt)/alpha_p/(2.-alpha_p);
  double knorm = sqrt(Ek_sq-nucqcd::mass_nucleon*nucqcd::mass_nucleon);
  double U_lf = getU(knorm);
  double W_lf = getW(knorm);

  double p_p_plus = alpha_p/2.*nucqcd::mass_d;
  double p_p_minus = (nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt)/p_p_plus;
  double p_z = (p_p_plus - p_p_minus)/2.;
  double pnorm = sqrt(p_z*p_z+pt*pt);

  double U_nr = getU(pnorm);
  double W_nr = getW(pnorm);

  lfratio = -((1-3./2.*pt*pt/knorm/knorm)*(2*U_lf+W_lf/sqrt(2.))*W_lf/sqrt(2.))/(U_lf*U_lf + W_lf*W_lf) ;
  lfratio = U_lf;

  nrratio = -((1-3./2.*pt*pt/pnorm/pnorm/(1+p_z/nucqcd::mass_nucleon))*(2*U_nr+W_nr/sqrt(2.))*W_nr/sqrt(2.))/(U_nr*U_nr + W_nr*W_nr) ;
  nrratio = W_lf;

}



void Poldeut::getLFdistributions(double alpha_p, double pt, double &S_L, double &S_T, double &deltaS_L, double &deltaS_T, double &deltaT_S_L, double &deltaT_S_T){

  double E = sqrt((pt*pt+nucqcd::mass_nucleon*nucqcd::mass_nucleon)/(alpha_p*(2.-alpha_p))); //MeV
  double kz = E*(alpha_p-1.);
  double knorm = sqrt(pt*pt+kz*kz);
  double costheta = kz/knorm;
  double sintheta = pt/knorm;
  if(knorm<1.E-02) {knorm=1.E-03;costheta=1.;sintheta=0.;}
  
  if(knorm>1.2E03) { S_L=S_T=1.;deltaS_L=deltaS_T=deltaT_S_L=deltaT_S_T=std::numeric_limits<double>::quiet_NaN() ; return;}
  
  double f0 = getU(knorm)*sqrt(E/(4.*PI));  //MeV-1
  double f2 = getW(knorm)*sqrt(E/(4.*PI)); //MeV-1

  double S_unpol = (f0*f0 + f2*f2)/(2-alpha_p);
  double S_tensor_L = -1./(2.-alpha_p)*(2.*f0+f2/sqrt(2.))*f2/sqrt(2.)*(1.-3./2.*sintheta*sintheta); 
  double S_tensor_T = -1./(2.-alpha_p)*(2.*f0+f2/sqrt(2.))*f2/sqrt(2.)*(1.-3./2.*costheta*costheta); 

  S_L = S_unpol+S_tensor_L;
  S_T = S_unpol+S_tensor_T;

  double C0L = 1-(E+kz)*pt*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt);
  double C2L = 1-(E+2.*nucqcd::mass_nucleon)*(E+kz)*pt*pt/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt)/(knorm*knorm);

  deltaS_L = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(C0L*f0-C2L*f2/sqrt(2.));

  double C0T = -(E+kz)*(E-kz+nucqcd::mass_nucleon)*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt);
  double C2T = (E+kz)*(-knorm*knorm+kz*(E+2.*nucqcd::mass_nucleon))*pt/(knorm*knorm*(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt));

  deltaS_T = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(C0T*f0-C2T*f2/sqrt(2.));

  double D0L = (E+kz)*(E-kz+nucqcd::mass_nucleon)*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt); 
  double D2L = -(E+kz)*(-knorm*knorm+(E+nucqcd::mass_nucleon/2.)*kz)*pt/(knorm*knorm*(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt));
  
  deltaT_S_L = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(D0L*f0+D2L*sqrt(2.)*f2);

  double D0T = 1.-(E+kz)*pt*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt);
  double D2T = 1.-(E+nucqcd::mass_nucleon/2)*(E+kz)*pt*pt/(knorm*knorm*(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt));
  
  deltaT_S_T = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(D0T*f0+D2T*sqrt(2.)*f2);

  return;
}


void Poldeut::getLFdistributions_new(double alpha_p, double pt, double &P_U, double &P_TLL, double &P_TLT, double &P_TTT, 
                        double &P_SLSL, double &P_STSL, double &P_SLST, double &P_STST_perp, double &P_STST_par){

  double E = sqrt((pt*pt+nucqcd::mass_nucleon*nucqcd::mass_nucleon)/(alpha_p*(2.-alpha_p))); //MeV
  double kz = E*(alpha_p-1.);
  double knorm = sqrt(pt*pt+kz*kz);
  double costheta = kz/knorm;
  double sintheta = pt/knorm;
  if(knorm<1.E-02) {knorm=1.E-03;costheta=1.;sintheta=0.;}
  
  double f0 = getU(knorm)*sqrt(E/(4.*PI));  //MeV-1
  double f2 = getW(knorm)*sqrt(E/(4.*PI)); //MeV-1

  P_U = (f0*f0 + f2*f2)/(2-alpha_p);
  P_TLL = -1./(2.-alpha_p)*(2.*f0+f2/sqrt(2.))*f2/sqrt(2.)*3./2.*(3.*costheta*costheta-1.); 
  P_TLT = -1./(2.-alpha_p)*(2.*f0+f2/sqrt(2.))*f2/sqrt(2.)*6.*costheta*sintheta; 
  P_TTT = -1./(2.-alpha_p)*(2.*f0+f2/sqrt(2.))*f2/sqrt(2.)*3./2.*sintheta*sintheta; 

  
  double C0L = 1-(E+kz)*pt*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt);
  double C2L = 1-(E+2.*nucqcd::mass_nucleon)*(E+kz)*pt*pt/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt)/(knorm*knorm);

  P_SLSL = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(C0L*f0-C2L*f2/sqrt(2.));

  double C0T = -(E+kz)*(E-kz+nucqcd::mass_nucleon)*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt);
  double C2T = (E+kz)*(-knorm*knorm+kz*(E+2.*nucqcd::mass_nucleon))*pt/(knorm*knorm*(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt));

  P_STSL = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(C0T*f0-C2T*f2/sqrt(2.));

  double D0L = (E+kz)*(E-kz+nucqcd::mass_nucleon)*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt); 
  double D2L = -(E+kz)*(-knorm*knorm+(E+nucqcd::mass_nucleon/2.)*kz)*pt/(knorm*knorm*(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt));
  
  P_SLST = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(D0L*f0+D2L*sqrt(2.)*f2);

  double D0T = 1.-(E+kz)*pt*pt/(E+nucqcd::mass_nucleon)/(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt);
  double D2T = 1.-(E+nucqcd::mass_nucleon/2)*(E+kz)*pt*pt/(knorm*knorm*(nucqcd::mass_nucleon*nucqcd::mass_nucleon+pt*pt));
  
  P_STST_perp = 1/(2.-alpha_p)*(f0-f2/sqrt(2.))*(D0T*f0+D2T*sqrt(2.)*f2);
  P_STST_par = 1./(2.-alpha_p)*(f0-f2/sqrt(2.))*(f0+sqrt(2.)*f2);

  return;
}

}  // namespace nucqcd
