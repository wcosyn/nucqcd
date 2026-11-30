#include <DIS/InclusiveCrossRes.hpp>
#include <DIS/Resonance.hpp>
#include <Tools/Core/AuxFunction.hpp>
#include <gsl/gsl_integration.h>

namespace nucqcd {


using namespace std;

namespace {
// cos theta of the spectator is integrated over [lo, hi], the range allowed by W_X^2 > m^2, with a small inset at the
// ends (as in the original, where the endpoints of the Romberg integration were moved in by 1e-4)
constexpr double costheta_inset = 1.E-04;
constexpr double pr_min_plane = 1.E-04; // [MeV] below this spectator momentum the plane-wave integrand is set to 0
constexpr double structure_min = 1.E-09; // structure function value below which the integrand is set to 0

// nodes and weights of the n-point Gauss-Legendre rule on [a,b]
std::vector<std::pair<double,double>> gauss_legendre(int n, double a, double b){
  std::vector<std::pair<double,double>> rule(n);
  gsl_integration_glfixed_table *table=gsl_integration_glfixed_table_alloc(n);
  for(int i=0;i<n;i++) gsl_integration_glfixed_point(a,b,i,&rule[i].first,&rule[i].second,table);
  gsl_integration_glfixed_table_free(table);
  return rule;
}
}

InclusiveCrossRes::InclusiveCrossRes(bool proton, string strucname, string wavename, 
				     ElectronKinematics &elec, int sym, int offshell, bool fixpropp, int k_c)
:massi(proton? nucqcd::mass_p:nucqcd::mass_n),
massr(proton? nucqcd::mass_n:nucqcd::mass_p),
symm(sym),
fixprop(fixpropp),
t_choice(0),
kin_choice(k_c),
przprime(0.),
prz(-9999.),
Wxprime2(0.),
otherWx2(0.),
offshellset(offshell),
precision(nucqcd::integration_prec),
n_pr(32),n_u(16),n_qt(24),n_phi(12),
electron(elec),
structure(proton,strucname){

  wf.reset(Deuteron::Wavefunction::CreateWavefunction(wavename));
  
}


double InclusiveCrossRes::calc_F2Dinc(double Q2,double x){
  numint::array<double,2> lower = {{0.,0.}};
  numint::array<double,2> upper = {{1.E03,1.}};
  auto integrand = [&](const numint::array<double,2> &v, numint::vector_d &out) { planewave_integrand(out,v[0],v[1],Q2,x); };
  numint::vector_d ret(1,0.);
  unsigned count=0;
  numint::cube({numint::IntegrationMethod::Adaptive, 1.E-08, precision*1.E-03, 1000, 200000}, integrand, lower, upper, ret, count, 0);
  return 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
}


void InclusiveCrossRes::planewave_integrand(numint::vector_d &result, double prnorm, double u, double Q2, double x){

  result=numint::vector_d(1,0.);
  if(prnorm<pr_min_plane) return;
  double Er=sqrt(massr*massr+prnorm*prnorm);
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  double lo=-1;
  double hi=1.;
  //Wx^2> massi^2
  double lowerlimit= -(-massi*massi-Q2+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm+2.*(nucqcd::mass_d-Er)*Q2/(2.*massi*x))/(2.*qvec*prnorm);
  if(lowerlimit>lo) {lo=lowerlimit;}
  if(hi<lo) return;
  lo+=costheta_inset; hi-=costheta_inset;
  if(hi<=lo) return;
  double costheta=lo+u*(hi-lo);
  double nu=Q2/(2.*massi*x);
  double Wx=sqrt(nucqcd::mass_d*nucqcd::mass_d-Q2+massr*massr+2.*nucqcd::mass_d*(nu-Er)-2.*nu*Er+2.*qvec*prnorm*costheta);
  Kinematics2to2 kin(nucqcd::mass_d,massr,Wx,"qsquared:wlab:pklab",Q2,nu,prnorm);
  //no phi integration, symmetry is already used in getInclStructure()
  double structfactor=structure.getInclStructure(kin,nucqcd::mass_d-Er);
  if(structfactor==0.||std::isnan(structfactor)) return;
  result[0]=(hi-lo)*structfactor*prnorm*prnorm*(pow(wf->GetUp(prnorm),2.)+pow(wf->GetWp(prnorm),2.))/(4.*PI)
	    *(nucqcd::mass_d/(2.*(nucqcd::mass_d-Er)));
}



void InclusiveCrossRes::calc_F2DincFSI(double &fsi1, double &fsi2, double Q2,double x){
  
  fsi1=fsi2=0.;
  double s = Q2*(nucqcd::mass_d/(massi*x)-1.)+nucqcd::mass_d*nucqcd::mass_d;
  size_t max=getResonance_vec().size();
  for(size_t res1=0; res1<getResonance_vec().size(); res1++) {
    if(pow(getResonance_vec()[res1].getMass()+massr,2.)>s){
      max = res1;
      break;
    }
  }
  const auto prgrid=gauss_legendre(n_pr,0.,1.E03);
  const auto ugrid=gauss_legendre(n_u,0.,1.);
  for(size_t res1=0; res1<max; res1++){
    for(size_t res2=0; res2<max; res2++){
      numint::vector_d out;
      double results[2]={0.,0.};
      for(const auto &pr : prgrid) for(const auto &u : ugrid){
	fsi_outer(out,pr.first,u.first,Q2,x,res1,res2);
	results[0]+=pr.second*u.second*out[0];
	results[1]+=pr.second*u.second*out[1];
      }
      double chi2 = sqrt(s*s-2.*s*(getResonance_vec()[res1].getMass2()+massr*massr)+pow(massr*massr-getResonance_vec()[res1].getMass2(),2.));
      fsi1+=results[0]*2.*PI*2.*massi/nucqcd::mass_d*chi2;
      fsi2+=results[1]*2.*PI*2.*massi/nucqcd::mass_d*chi2;                
    }
  }
}


void InclusiveCrossRes::fsi_outer(numint::vector_d &results, double prnorm, double u, double Q2, double x, size_t res1, size_t res2){

  results=numint::vector_d(2,0.);
  if(prnorm<1.E-03) return;
  double Er=sqrt(massr*massr+prnorm*prnorm);
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  double lo=-1;
  double hi=1.;
  //Wx^2> massi^2
  double lowerlimit= -(-massi*massi-Q2+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm+2.*(nucqcd::mass_d-Er)*Q2/(2.*massi*x))/(2.*qvec*prnorm);
  if(lowerlimit>lo) {lo=lowerlimit;}
  if(hi<lo) return;
  lo+=costheta_inset; hi-=costheta_inset;
  if(hi<=lo) return;
  double costheta=lo+u*(hi-lo);
  double nu=Q2/(2.*massi*x);
  Wxprime2=nucqcd::mass_d*nucqcd::mass_d-Q2+massr*massr+2.*nucqcd::mass_d*(nu-Er)-2.*nu*Er+2.*qvec*prnorm*costheta;
  // the two kinematics objects of the original (one per resonance order) were identical
  Kinematics2to2 kin(nucqcd::mass_d,massr,sqrt(Wxprime2),"qsquared:wlab:pklab",Q2,nu,prnorm);
  double structfactor=structure.getInclStructure(kin,nucqcd::mass_d-Er);
  // (the original wrote abs(structfactor<1E-09), which is the same as this for a structure function >= 0)
  if(structfactor<structure_min||std::isnan(structfactor)) return;
  complex<double> wave[12];
  for(int i=0;i<12;i++) wave[i] = wf->DeuteronPState((i/4)*2-2, ((i/2)%2)*2-1, (i%2)*2-1, nucqcd::Vector3(prnorm*sqrt(1.-costheta*costheta),0.,
								   prnorm*costheta)); 

  const double prt=kin.GetPklab()*sqrt(1.-kin.GetCosthklab()*kin.GetCosthklab());
  const double Erspec=sqrt(massr*massr+kin.GetPklab()*kin.GetPklab());
  prz=kin.GetPklab()*kin.GetCosthklab();
  const double przbefore=prz;

  // the loop of the rescattering: transverse momentum q_t (Gauss-Legendre) and its azimuth (the integrand is smooth and
  // periodic, and symmetric under phi -> -phi because the spin-summed overlap of the two wave functions only depends on
  // p.p': the trapezoid rule at the midpoints of n_phi intervals of [0, pi], counted twice), both amplitudes at once
  const auto qtgrid=gauss_legendre(n_qt,0.,1.E03);
  const double dphi=PI/n_phi;
  double qres[2]={0.,0.};
  for(const auto &q : qtgrid){
    const double qt=q.first;
    if(qt<1.E-03) continue;
    for(int k=0;k<n_phi;k++){
      const double qphi=(k+0.5)*dphi;
      double sinqphi,cosqphi;
      sincos(qphi,&sinqphi,&cosqphi);
      double pt2=prt*prt+qt*qt-2.*prt*qt*cosqphi;
      double cosphiprime = (prt-qt*cosqphi)/sqrt(pt2);
      double sinphiprime = -qt*sinqphi/sqrt(pt2);
      if(abs(pt2)<1.E-03){
	pt2=0.;
	cosphiprime=1.;
	sinphiprime=0.;
      }
      const double w=2.*q.second*dphi*qt;
      prz=przbefore; //(get_prz uses it; fsi_amplitude is called twice per point)
      qres[0]+=w*fsi_amplitude(0,qt,prt,pt2,cosphiprime,sinphiprime,Erspec,kin,wave,res1,res2);
      qres[1]+=w*fsi_amplitude(1,qt,prt,pt2,cosphiprime,sinphiprime,Erspec,kin,wave,res1,res2);
    }
  }

  double front=1./(32.*PI*PI*3.)*sqrt(nucqcd::mass_d/(2.*(nucqcd::mass_d-Er)*Er))
		*structfactor/kin.GetKlab()*prnorm*prnorm*(hi-lo);
  results[0]=front*qres[0];
  results[1]=front*qres[1];
}


double InclusiveCrossRes::fsi_amplitude(int which, double qt, double prt, double pt2, double cosphiprime, double sinphiprime,
					double Er, Kinematics2to2 &pkin, const complex<double> *wave, size_t res1, size_t res2){

  const bool first = (which==0);
  // the resonance that goes with the spectator before the rescattering (a) and after it (b)
  const size_t ra = first? res1 : res2;
  const size_t rb = first? res2 : res1;
  const std::vector<Resonance> &rv = getResonance_vec();

  //not fixed masses in the propagator: otherWx2 is set by get_prz, < 0 if there is no solution
  if(!fixprop) otherWx2=-1.;
  get_prz(pt2,Er,&pkin,first? 1 : 0,res1,res2);
  if(!fixprop && otherWx2<0.) return 0.;

  double pprime = sqrt(pt2+przprime*przprime);
  double sinthetaprime=sqrt(pt2)/pprime;
  if(pprime<1.E-03) sinthetaprime=0.;
  double Erprime=sqrt(massr*massr+pprime*pprime);
  const double K=pkin.GetKlab();
  const double S=pkin.GetS();
  //too high spectator momentum
  //s<(Er+sqrt(MRa^2+(q-pr)^2))^2-q^2 or s<(Er'+sqrt(MRb^2+(q-pr')^2))^2-q^2
  bool toohigh = (S<pow(Er+sqrt(rv[ra].getMass2()+K*K+pkin.GetPklab()*pkin.GetPklab()-2.*prz*K),2.)-K*K)
	       ||(S<pow(Erprime+sqrt(rv[rb].getMass2()+K*K+pprime*pprime-2.*przprime*K),2.)-K*K);
  if(Erprime>nucqcd::mass_d||(toohigh&&kin_choice)) return 0.;

  double t=0.;
  if(t_choice==0) {
    t=(Er-Erprime)*(Er-Erprime)-(prz-przprime)*(prz-przprime)-qt*qt;
  }
  if(t_choice==1){
    double Ex = sqrt(rv[res1].getMass2()+(K-prz)*(K-prz)+prt*prt);
    double Exprime = sqrt(rv[res2].getMass2()+(K-przprime)*(K-przprime)+pt2);
    t = (Ex-Exprime)*(Ex-Exprime)-(prz-przprime)*(prz-przprime)-qt*qt;
  }

  double offshellness=0.;
  if(offshellset==0){
    // (the original uses prz, before the rescattering, for the first order and przprime for the second; kept)
    double massdiff=(nucqcd::mass_d-Erprime)*(nucqcd::mass_d-Erprime)-pprime*pprime-massi*massi
		    +2.*pkin.GetWlab()*(nucqcd::mass_d-Erprime-massi)+2.*K*(first? prz : przprime);
    offshellness=exp((rv[res1].getBeta()+rv[res2].getBeta())/2.*massdiff);
  }
  if(offshellset==1) {
    double onshellm=-pkin.GetQsquared()+massi*massi+2.*pkin.GetWlab()*massi;
    double lambda=(rv[res1].getLambda()+rv[res2].getLambda())/2.;
    offshellness=pow(lambda*lambda-onshellm,2.)/(pow(rv[res1].getMass2()-onshellm,2.)+pow(lambda*lambda-onshellm,2.));
  }
  if(offshellset==2){
    offshellness=exp(((rv[res1].getBetaoff()+rv[res2].getBetaoff())
		      -(rv[res1].getBeta()+rv[res2].getBeta()))*t/4.);
  }
  if(offshellset==3) offshellness=0.;
  if(offshellset==4) offshellness=1.;
  complex<double> wave2[12];
  nucqcd::Vector3 vecprime(pprime*sinthetaprime*cosphiprime,pprime*sinthetaprime*sinphiprime,przprime);
  // the off-shell part comes with a minus sign in the first order and a plus sign in the second, as in the original
  const double sign = first? -1. : 1.;
  for(int i=0;i<12;i++) wave2[i] = wf->DeuteronPState((i/4)*2-2, ((i/2)%2)*2-1, (i%2)*2-1, vecprime)
		    +sign*offshellness*wf->DeuteronPStateOff((i/4)*2-2, ((i/2)%2)*2-1, (i%2)*2-1, vecprime); 
  complex<double> temp=0.;
  for(int i=0;i<12;i++) temp+= first? wave[i]*conj(wave2[i]) : conj(wave[i])*wave2[i];
  return imag(scatter(t,pkin.GetQsquared(),res1,res2)*temp
	      *sqrt(nucqcd::mass_d/(2.*(nucqcd::mass_d-Erprime)*Erprime)));
}


void InclusiveCrossRes::get_prz(double pt2, double Er, Kinematics2to2 *pkin, int first, size_t res1, size_t res2){

  if(fixprop){
    przprime=0.;
    for(int i=0;i<1;i++){
      double f_Erprime=sqrt(massr*massr+pt2+przprime*przprime);  //guess for on-shell energy of initial spectator
      double f_prz=prz-(pkin->GetWlab()+nucqcd::mass_d)/pkin->GetKlab()*(Er-f_Erprime);  //new value for prz 
      //add mass diff term if necessary
      if(symm==0){
	if(first/*&&(getResonance_vec()[res1].getMass2()<getResonance_vec()[res1].getMass2())*/) 
	  f_prz-=(getResonance_vec()[res1].getMass2()-getResonance_vec()[res2].getMass2())/(2.*pkin->GetKlab());
	if((!first)/*&&(getResonance_vec()[res1].getMass2()>getResonance_vec()[res1].getMass2())*/) 
	  f_prz-=(getResonance_vec()[res2].getMass2()-getResonance_vec()[res1].getMass2())/(2.*pkin->GetKlab());
      }
      if(symm==-1){
	if(first&&(getResonance_vec()[res1].getMass2()<getResonance_vec()[res2].getMass2())) 
	  f_prz-=(getResonance_vec()[res1].getMass2()-getResonance_vec()[res2].getMass2())/(2.*pkin->GetKlab());
	if((!first)&&(getResonance_vec()[res1].getMass2()<getResonance_vec()[res2].getMass2())) 
	  f_prz-=(getResonance_vec()[res2].getMass2()-getResonance_vec()[res1].getMass2())/(2.*pkin->GetKlab());
      }
      //check convergence
      if((abs((przprime-f_prz)/f_prz)<1e-03)) {przprime = f_prz; return;}
      //start again
      przprime=f_prz;
      //otherWx2=f_Wxprime2;  
    }
    //no real convergence
  }
  else{
      
    przprime=0.;
    for(int i=0;i<1;i++){
      double f_Erprime=sqrt(massr*massr+pt2+przprime*przprime);  //guess for on-shell energy of initial spectator
      //guess for invariant mass initial X'
      double f_Wxprime2=-pkin->GetQsquared()
			+pow(nucqcd::mass_d-f_Erprime,2.)-pt2-przprime*przprime
			+2.*pkin->GetWlab()*(nucqcd::mass_d-f_Erprime)+2.*pkin->GetKlab()*przprime;
			
      double f_prz=prz-(pkin->GetWlab()+nucqcd::mass_d)/pkin->GetKlab()*(Er-f_Erprime);  //new value for prz 
      //add mass diff term if necessary
      if(symm==0){
	if(first/*&&(Wxprime2<f_Wxprime2)*/) f_prz-=(Wxprime2-f_Wxprime2)/(2.*pkin->GetKlab());
	if((!first)/*&&(Wxprime2>f_Wxprime2)*/) f_prz-=(Wxprime2-f_Wxprime2)/(2.*pkin->GetKlab());
      }
      if(symm==-1){
	if(first&&(Wxprime2<f_Wxprime2)) f_prz-=(Wxprime2-f_Wxprime2)/(2.*pkin->GetKlab());
	if((!first)&&(Wxprime2>f_Wxprime2)) f_prz-=(Wxprime2-f_Wxprime2)/(2.*pkin->GetKlab());
      }
      //check convergence
      if((abs((przprime-f_prz)/f_prz)<1e-03)) {
	przprime = f_prz; 
	f_Erprime=sqrt(massr*massr+pt2+przprime*przprime);
	otherWx2=-pkin->GetQsquared()
			+pow(nucqcd::mass_d-f_Erprime,2.)-pt2-przprime*przprime
			+2.*pkin->GetWlab()*(nucqcd::mass_d-f_Erprime)+2.*pkin->GetKlab()*przprime;
	return;	
      }
      //start again
      przprime=f_prz;
      otherWx2=f_Wxprime2;  
    }
  }

  return;
}

complex<double> InclusiveCrossRes::scatter(double t, double Q2, size_t res1, size_t res2){
  double sigma = (getResonance_vec()[res1].getSigma(Q2)+getResonance_vec()[res2].getSigma(Q2))/2.;
  double beta = (getResonance_vec()[res1].getBeta()+getResonance_vec()[res2].getBeta())/2.;
  double epsilon = (getResonance_vec()[res1].getEpsilon()+getResonance_vec()[res2].getEpsilon())/2.;
  return getResonance_vec()[res1].getCoeff()*conj(getResonance_vec()[res2].getCoeff())*sigma*(nucqcd::i_unit+epsilon)*exp(beta*t/2.); 
}

}  // namespace nucqcd




