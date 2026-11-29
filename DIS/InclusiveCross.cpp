#include <DIS/InclusiveCross.hpp>
#include <Tools/Core/Utilfunctions.hpp>
#include <Tools/Core/AuxFunction.hpp>

namespace nucqcd {

// #include <gsl/gsl_poly.h>

using namespace std;

InclusiveCross::InclusiveCross(bool proton, string strucname, string wavename, ElectronKinematics &elec, 
			       std::vector<double> & res,int offshell, 
				double sigmain,double betain, double epsilonin, double betaoffin, double lambdain)
:sigma(sigmain/10.*nucqcd::inv_hbarc*nucqcd::inv_hbarc),
beta(betain*1.E-06),
epsilon(epsilonin),
betaoff(betaoffin*1.E-06),
lambda(lambdain*1.E+06),
massi(proton? nucqcd::mass_p:nucqcd::mass_n),
massr(proton? nucqcd::mass_n:nucqcd::mass_p),
resonances(res),
offshellset(offshell),
electron(elec),
structure(proton,strucname){

  wf.reset(Deuteron::Wavefunction::CreateWavefunction(wavename));
  
}


double InclusiveCross::calc_F2Dinc(double Q2,double x){
  
  double result;
  double prestimate=0.,cosestimate=0.;
//   rombergerN(this,&InclusiveCross::int_pr,0.,1.e03,1,&result,nucqcd::integration_prec,3,7,&prestimate, x, Q2, &cosestimate);
//   return 2.*PI*2.*massi/nucqcd::mass_d*result;
  numint::array<double,2> lower = {{0.,-1.}};
  numint::array<double,2> upper = {{1.E03,1.}};
  auto integrand = [&](const numint::array<double,2> &xv, numint::vector_d &out) { InclusiveCross::planewave_int(out,xv[0],xv[1],*this,Q2,x,0.); };
  auto mdf = numint::make_mdfunction<numint::vector_d,2>(integrand);
  numint::vector_d ret(1,0.);
  int res=90;
  unsigned count=0;
//     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
  res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E02,2E04,ret,count,0);
//     cout << res << " " << count << endl;
  return 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
  
}

void InclusiveCross::planewave_int(numint::vector_d & result, double prnorm, double costheta,
				   InclusiveCross& cross, double Q2, double x, double thetapol){
  
  result=numint::vector_d(1,0.);
  if(prnorm<1.E-03) { result[0]=0.; return;}
  double Er=sqrt(cross.massr*cross.massr+prnorm*prnorm);
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.massi*x),2.));
  //Wx^2> massi^2
  double lowerlimit= -(-cross.massi*cross.massi-Q2+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm+2.*(nucqcd::mass_d-Er)*Q2/(2.*cross.massi*x))/(2.*qvec*prnorm);
  if(lowerlimit>costheta) {result[0]=0.;return;}
  if(1.<lowerlimit){ result[0]=0.; return;}
  double nu=Q2/(2.*cross.massi*x);
  double Wx=sqrt(nucqcd::mass_d*nucqcd::mass_d-Q2+cross.massr*cross.massr+2.*nucqcd::mass_d*(nu-Er)-2.*nu*Er+2.*qvec*prnorm*costheta);
  Kinematics2to2 kin(nucqcd::mass_d,cross.massr,Wx,"qsquared:wlab:pklab",Q2,nu,prnorm);
  double structfactor=cross.structure.getInclStructure(kin,nucqcd::mass_d-Er);
  if((abs(structfactor)<1E-09)||std::isnan(structfactor)||std::isinf(structfactor)) {result[0]=0.; return; }
  //no phi integration, symmetry is already used in getInclStructure()
  result[0]=prnorm*prnorm*(pow(cross.wf->GetUp(prnorm),2.)+pow(cross.wf->GetWp(prnorm),2.))/(4.*PI)*(nucqcd::mass_d/(2.*(nucqcd::mass_d-Er)))*structfactor;
//   /*if(cross.massr==nucqcd::mass_n) */cout << prnorm << " " << costheta << " " << result[0] << " " << result[0]/prnorm/prnorm << endl;
  return;
  

}

void InclusiveCross::calc_Azzinc(double &Azz, double &cross, double Q2,double x, double thetapol){
  
  double result;
  double prestimate=0.,cosestimate=0.;
//   rombergerN(this,&InclusiveCross::int_pr,0.,1.e03,1,&result,nucqcd::integration_prec,3,7,&prestimate, x, Q2, &cosestimate);
//   return 2.*PI*2.*massi/nucqcd::mass_d*result;
  numint::array<double,2> lower = {{0.,-1.}};
  numint::array<double,2> upper = {{1.E03,1.}};
  auto integrand = [&](const numint::array<double,2> &xv, numint::vector_d &out) { InclusiveCross::Azzplanewave_int(out,xv[0],xv[1],*this,Q2,x,thetapol); };
  auto mdf = numint::make_mdfunction<numint::vector_d,2>(integrand);
  numint::vector_d ret(2,0.);
  int res=90;
  unsigned count=0;
//     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
  res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E02,2E04,ret,count,0);
//     cout << res << " " << count << endl;
  Azz= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
  cross= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
}

void InclusiveCross::Azzplanewave_int(numint::vector_d & result, double prnorm, double costheta,
				   InclusiveCross& cross, double Q2, double x, double thetapol){
  
  result=numint::vector_d(2,0.);
  if(prnorm<1.E-03) { result[0]=result[1]=0.; return;}
  double Er=sqrt(cross.massr*cross.massr+prnorm*prnorm);
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.massi*x),2.));
  //Wx^2> massi^2
  double lowerlimit= -(-cross.massi*cross.massi-Q2+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm+2.*(nucqcd::mass_d-Er)*Q2/(2.*cross.massi*x))/(2.*qvec*prnorm);
  if(lowerlimit>costheta) {result[0]=result[1]=0.;return;}
  if(1.<lowerlimit){ result[0]=result[1]=0.; return;}
  double nu=Q2/(2.*cross.massi*x);
  double Wx=sqrt(nucqcd::mass_d*nucqcd::mass_d-Q2+cross.massr*cross.massr+2.*nucqcd::mass_d*(nu-Er)-2.*nu*Er+2.*qvec*prnorm*costheta);
  Kinematics2to2 kin(nucqcd::mass_d,cross.massr,Wx,"qsquared:wlab:pklab",Q2,nu,prnorm);
  double structfactor=cross.structure.getDeutStructure(kin,cross.electron,nucqcd::mass_d-Er,1,0.);
  if((abs(structfactor)<1E-09)||std::isnan(structfactor)||std::isinf(structfactor)) {result[0]=0.; return; }
  double ResTandL, ResTT, ResTL;
  cross.structure.getResponses(kin,cross.electron,ResTandL,ResTT,ResTL,nucqcd::mass_d-Er);
  if((abs(ResTandL)<1E-09)||std::isnan(ResTandL)||std::isinf(ResTandL)) {result[0]=result[1]=0.; return; }
  //no phi integration, symmetry is already used in getInclStructure()
  result[1]=prnorm*prnorm*(pow(cross.wf->GetUp(prnorm),2.)+pow(cross.wf->GetWp(prnorm),2.))/(4.*PI)*(nucqcd::mass_d/(2.*(nucqcd::mass_d-Er)))*structfactor;
//   /*if(cross.massr==nucqcd::mass_n) */cout << prnorm << " " << costheta << " " << result[0] << " " << result[0]/prnorm/prnorm << endl;
  double sintheta=sqrt(1.-costheta*costheta);
  complex<double> dens1(0.),dens2(0.),dens3(0.),dens4(0.),dens5(0.);
  for(int spini=-1;spini<=0;spini+=2){
    for(int spinr=-1;spinr<=1;spinr+=2){
      complex<double> wavemin=cross.wf->DeuteronPState(-2, spini, spinr, nucqcd::Vector3(kin.GetPklab()*sintheta,
								     0.,
								     kin.GetPklab()*kin.GetCosthklab()));
      complex<double> wavezero=cross.wf->DeuteronPState(0, spini, spinr, nucqcd::Vector3(kin.GetPklab()*sintheta,
								     0.,
								     kin.GetPklab()*kin.GetCosthklab()));
      complex<double> waveplus=cross.wf->DeuteronPState(2, spini, spinr, nucqcd::Vector3(kin.GetPklab()*sintheta,
								     0.,
								     kin.GetPklab()*kin.GetCosthklab()));
								    
      dens1+=norm(wavemin)+norm(waveplus)-2.*norm(wavezero);
      dens2+=wavemin*conj(wavezero)+wavezero*conj(wavemin)-wavezero*conj(waveplus)-waveplus*conj(wavezero);
      dens3+=wavemin*conj(waveplus)+waveplus*conj(wavemin);
//       dens4+=wavemin*conj(wavezero)-wavezero*conj(wavemin)-wavezero*conj(waveplus)+waveplus*conj(wavezero);
//       dens5+=-wavemin*conj(waveplus)+waveplus*conj(wavemin);      
    }
  }
  //polarization is along beam not along virtual photon direction so we have to include density matrix rotations
  //cout << kin.GetMesonMass() << " " << kin.GetPklab() << " " << kin.GetCosthklab() << endl;
  result[0]=real(2./3.*prnorm*prnorm*(nucqcd::mass_d/(2.*(nucqcd::mass_d-Er)))*(
    (ResTandL*dens1*(1.+3.*cos(2.*thetapol))/4.)
    +(3./(4.*sqrt(2.))*sin(2.*thetapol)*dens2*ResTL)
    +3./8.*(1.-cos(2.*thetapol))*dens3*ResTT));
  return;
  

}



void InclusiveCross::calc_F2DincFSI(double &fsi1, double &fsi2, double Q2,double x){
  
//   double results[2];
//   double prestimate=0.,cosestimate=0.;
//   rombergerN(this,&InclusiveCross::int_pr_fsi,0.,1.e03,2,results,nucqcd::integration_prec,3,7,&prestimate, x, Q2, &cosestimate);
//   //fsi1: integration spec momentum of x1 first
//   //fsi2: integration spec momentum of x2 first
//   fsi1=results[0]*2.*PI*2.*massi/nucqcd::mass_d;
//   fsi2=results[1]*2.*PI*2.*massi/nucqcd::mass_d;
 //cout << fsi1 << " " << fsi2 << endl;
  fsi1=fsi2=0.;
  numint::array<double,4> lower = {{0.,-1.,0.,0.}};
  numint::array<double,4> upper = {{1.E03,1.,1.E03,2.*PI}};
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,4> &xv, numint::vector_d &out) { InclusiveCross::FSI_int(out,xv[0],xv[1],xv[2],xv[3],*this,Q2,x,0.,cur_it,cur_it2); };
  auto mdf = numint::make_mdfunction<numint::vector_d,4>(integrand);
  numint::vector_d ret(2,0.);
  for(size_t it=0; it<resonances.size(); it++){
    cur_it=it;
  int res=90;
    unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
    res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E03,6E04,ret,count,0);
  //   cout << res << " " << count << endl;
    fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
    fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
  }
  return;
}

void InclusiveCross::FSI_int(numint::vector_d & result, double prnorm, double costheta, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x, double thetapol, 
		      size_t itt, size_t it2){
			
  result=numint::vector_d(2,0.);
  if(prnorm<1.E-03||qt<1.E-03) { result[0]=result[1]=0.; return;}
  double Er=sqrt(cross.massr*cross.massr+prnorm*prnorm);
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.massi*x),2.));
  //Wx^2> massi^2
  double lowerlimit= -(-cross.massi*cross.massi-Q2+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm+2.*(nucqcd::mass_d-Er)*Q2/(2.*cross.massi*x))/(2.*qvec*prnorm);
  if(lowerlimit>costheta) {result[0]=result[1]=0.;return;}
  if(1.<lowerlimit){ result[0]=result[1]=0.; return;}
  double nu=Q2/(2.*cross.massi*x);
  cross.Wxprime2=nucqcd::mass_d*nucqcd::mass_d-Q2+cross.massr*cross.massr+2.*nucqcd::mass_d*(nu-Er)-2.*nu*Er+2.*qvec*prnorm*costheta;
  Kinematics2to2 kin(nucqcd::mass_d,cross.massr,sqrt(cross.Wxprime2),"qsquared:wlab:pklab",Q2,nu,prnorm);

  double structfactor=cross.structure.getInclStructure(kin,nucqcd::mass_d-Er);
  if((abs(structfactor)<1E-09)||std::isnan(structfactor)||std::isinf(structfactor)) {result[0]=result[1]=0.; return; }
  //no phi integration, symmetry is already used in getInclStructure()
  double chi=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.Wxprime2+cross.massr*cross.massr)
	      +pow(cross.massr*cross.massr-cross.Wxprime2,2.));
  complex<double> wave[6];
  for(int i=0;i<6;i++){
    wave[i] = cross.wf->DeuteronPState((i/4)*2-2, ((i/2)%2)*2-1, (i%2)*2-1, nucqcd::Vector3(prnorm*sqrt(1.-costheta*costheta),0.,
								   prnorm*costheta)); 
  }
  double prt=kin.GetPklab()*sqrt(1.-kin.GetCosthklab()*kin.GetCosthklab());
  double sinqphi,cosqphi;
  sincos(qphi,&sinqphi,&cosqphi);
  double pt2=prt*prt+qt*qt-2.*prt*qt*cosqphi;  
  double prz=kin.GetPklab()*kin.GetCosthklab();
  double cosphiprime = (prt-qt*cosqphi)/sqrt(pt2);
  double sinphiprime = -qt*sinqphi/sqrt(pt2);
  if(abs(pt2)<1.E-03){
    pt2=0.;
    cosphiprime=1.;
    sinphiprime=0.;
  }

  vector<double> res_result;
  res_result=vector<double>(2,0.);
  cross.otherWx2=cross.resonances[itt]*cross.resonances[itt];
  double przprime = cross.get_prz_res(pt2,cross.otherWx2,kin);
  if(abs(przprime+1.E09)<1.E-02){result[0]=result[1]=0.; return;}
  double pprime = sqrt(pt2+przprime*przprime);
  double costhetaprime=przprime/pprime;
  double sinthetaprime=sqrt(pt2)/pprime;
  if(pprime<1.E-03) {costhetaprime=1.;sinthetaprime=0.;}
  Kinematics2to2 kin2(nucqcd::mass_d,cross.massr,sqrt(cross.otherWx2),"qsquared:wlab:pklab",Q2,nu,pprime);
  double Erprime=sqrt(cross.massr*cross.massr+pprime*pprime);
  double xprime=kin.GetQsquared()/(2.*((nucqcd::mass_d-Erprime)*kin.GetWlab()+przprime*kin.GetKlab())
      -cross.massi*cross.massi+pow(nucqcd::mass_d-Erprime,2.)-pprime*pprime);
  if((Erprime>nucqcd::mass_d)/*||xprime>1*/) {result[0]=result[1]=0.; return;}
  double structfactor2=cross.structure.getInclStructure(kin2,nucqcd::mass_d-Erprime);
  if((abs(structfactor2)<1E-09)||std::isnan(structfactor2)||std::isinf(structfactor2)) {result[0]=result[1]=0.; return; }
  res_result[0]=res_result[1]=prnorm*prnorm*sqrt(structfactor*structfactor2)/(abs(kin.GetKlab()-przprime/Erprime*(nucqcd::mass_d+nu))*32.*PI*PI*3.)
		*nucqcd::mass_d/sqrt(4.*(nucqcd::mass_d-Er)*Er*(nucqcd::mass_d-Erprime)*Erprime)*qt;
  //double t=2.*massr-2.*Er*Erprime+2.*prz*prz+2.*prt*pt*cos(phiprime-phi);
  //t = (ps-ps')^2
  double t=(Er-Erprime)*(Er-Erprime)-(prz-przprime)*(prz-przprime)-qt*qt;
  complex<double> wave2[6];
  nucqcd::Vector3 vecprime(pprime*sinthetaprime*cosphiprime,pprime*sinthetaprime*sinphiprime,przprime);
  for(int i=0;i<6;i++){
    wave2[i] = cross.wf->DeuteronPState((i/4)*2-2, ((i/2)%2)*2-1, (i%2)*2-1, vecprime);
  }
  complex<double> temp=0.;
  for(int i=0;i<6;i++){
    temp+=wave[i]*conj(wave2[i]);
  }
  cross.sigma=InclusiveCross::sigmaparam(cross.Wxprime2,kin.GetQsquared());
  res_result[0]*= imag(cross.scatter(t)*2.*temp)*chi; //factor 2 due to symmetry	
  cross.sigma=InclusiveCross::sigmaparam(cross.otherWx2,kin.GetQsquared());
  double chi2=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.otherWx2+cross.massr*cross.massr)
	  +pow(cross.massr*cross.massr-cross.otherWx2,2.));
  res_result[1]*=imag(cross.scatter(t)*2.*conj(temp))*chi2; //factor 2 due to symmetry
	  
  result[0]+=res_result[0]; result[1]+= res_result[1];  
//   if(cross.massr==nucqcd::mass_n) cout << prnorm << " " << costheta << " " << pprime << " " << costhetaprime << " " << t << " " << qt << " " << 
//     sqrt(nucqcd::mass_d*nucqcd::mass_d+cross.massr*cross.massr-Q2+2.*nucqcd::mass_d*(nu-Erprime)-2.*nu*Erprime+qvec*przprime) << " " << result[0] << " " << result[0]/prnorm/prnorm << endl;
  
  return;
  

}

void InclusiveCross::calc_AzzincFSI(double &Azz1, double &Azz2, double &fsi1, double &fsi2, double Q2,double x, double thetapol){
  
//   double results[2];
//   double prestimate=0.,cosestimate=0.;
//   rombergerN(this,&InclusiveCross::int_pr_fsi,0.,1.e03,2,results,nucqcd::integration_prec,3,7,&prestimate, x, Q2, &cosestimate);
//   //fsi1: integration spec momentum of x1 first
//   //fsi2: integration spec momentum of x2 first
//   fsi1=results[0]*2.*PI*2.*massi/nucqcd::mass_d;
//   fsi2=results[1]*2.*PI*2.*massi/nucqcd::mass_d;
 //cout << fsi1 << " " << fsi2 << endl;
  Azz1=Azz2=fsi1=fsi2=0.;
  numint::array<double,4> lower = {{0.,-1.,0.,0.}};
  numint::array<double,4> upper = {{1.E03,1.,1.E03,2.*PI}};
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,4> &xv, numint::vector_d &out) { InclusiveCross::AzzFSI_int(out,xv[0],xv[1],xv[2],xv[3],*this,Q2,x,thetapol,cur_it,cur_it2); };
  auto mdf = numint::make_mdfunction<numint::vector_d,4>(integrand);
  numint::vector_d ret(4,0.);
  for(size_t it=0; it<resonances.size(); it++){
    cur_it=it;
  int res=90;
    unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
    res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E03,6E04,ret,count,0);
  //   cout << res << " " << count << endl;
    fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[2];
    fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[3];
    Azz1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
    Azz2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
  }
  return;
}

void InclusiveCross::AzzFSI_int(numint::vector_d & result, double prnorm, double costheta, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x, double thetapol, size_t itt, size_t it2){
			
  result=numint::vector_d(4,0.);
  if(prnorm<1.E-03||qt<1.E-03) { result[0]=result[1]=result[2]=result[3]=0.; return;}
  double Er=sqrt(cross.massr*cross.massr+prnorm*prnorm);
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.massi*x),2.));
  //Wx^2> massi^2
  double lowerlimit= -(-cross.massi*cross.massi-Q2+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm+2.*(nucqcd::mass_d-Er)*Q2/(2.*cross.massi*x))/(2.*qvec*prnorm);
  if(lowerlimit>costheta) {result[0]=result[1]=result[2]=result[3]=0.;return;}
  if(1.<lowerlimit){ result[0]=result[1]=result[2]=result[3]=0.; return;}
  double nu=Q2/(2.*cross.massi*x);
  cross.Wxprime2=nucqcd::mass_d*nucqcd::mass_d-Q2+cross.massr*cross.massr+2.*nucqcd::mass_d*(nu-Er)-2.*nu*Er+2.*qvec*prnorm*costheta;
  Kinematics2to2 kin(nucqcd::mass_d,cross.massr,sqrt(cross.Wxprime2),"qsquared:wlab:pklab",Q2,nu,prnorm);

  double structfactor=cross.structure.getDeutStructure(kin,cross.electron,nucqcd::mass_d-Er,1,0.);
  if((abs(structfactor)<1E-09)||std::isnan(structfactor)||std::isinf(structfactor)) {result[0]=result[1]=result[2]=result[3]=0.; return; }
  double ResTandL, ResTT, ResTL;
  cross.structure.getResponses(kin,cross.electron,ResTandL,ResTT,ResTL,nucqcd::mass_d-Er);
  if((abs(ResTandL)<1E-09)||std::isnan(ResTandL)||std::isinf(ResTandL)) {result[0]=result[1]=result[2]=result[3]=0.; return; }
  //no phi integration, symmetry is already used in getInclStructure()
  double chi=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.Wxprime2+cross.massr*cross.massr)
	      +pow(cross.massr*cross.massr-cross.Wxprime2,2.));
  complex<double> wave[6];
  for(int i=0;i<6;i++){
//     cout << (i/4)*2-2 << " " << ((i/2)%2)*2-1 << " " << (i%2)*2-1 << endl;
//     cout << (i/2)*2-2 << " " << (i%2)*2-1 << endl;
    wave[i] = cross.wf->DeuteronPState((i/2)*2-2, -1, (i%2)*2-1, nucqcd::Vector3(prnorm*sqrt(1.-costheta*costheta),0.,
								   prnorm*costheta)); 
  }
  double prt=kin.GetPklab()*sqrt(1.-kin.GetCosthklab()*kin.GetCosthklab());
  double sinqphi,cosqphi;
  sincos(qphi,&sinqphi,&cosqphi);
  double pt2=prt*prt+qt*qt-2.*prt*qt*cosqphi;  
  double prz=kin.GetPklab()*kin.GetCosthklab();
  double cosphiprime = (prt-qt*cosqphi)/sqrt(pt2);
  double sinphiprime = -qt*sinqphi/sqrt(pt2);
  if(abs(pt2)<1.E-03){
    pt2=0.;
    cosphiprime=1.;
    sinphiprime=0.;
  }

  vector<double> res_result;
  res_result=vector<double>(4,0.);
  cross.otherWx2=cross.resonances[itt]*cross.resonances[itt];
  double przprime = cross.get_prz_res(pt2,cross.otherWx2,kin);
  if(abs(przprime+1.E09)<1.E-02){result[0]=result[1]=result[2]=result[3]=0.; return;}
  double pprime = sqrt(pt2+przprime*przprime);
  double costhetaprime=przprime/pprime;
  double sinthetaprime=sqrt(pt2)/pprime;
  if(pprime<1.E-03) {costhetaprime=1.;sinthetaprime=0.;}
  Kinematics2to2 kin2(nucqcd::mass_d,cross.massr,sqrt(cross.otherWx2),"qsquared:wlab:pklab",Q2,nu,pprime);
  double Erprime=sqrt(cross.massr*cross.massr+pprime*pprime);
  double xprime=kin.GetQsquared()/(2.*((nucqcd::mass_d-Erprime)*kin.GetWlab()+przprime*kin.GetKlab())
      -cross.massi*cross.massi+pow(nucqcd::mass_d-Erprime,2.)-pprime*pprime);
  if((Erprime>nucqcd::mass_d)/*||xprime>1*/) {result[0]=result[1]=result[2]=result[3]=0.; return;}
  double structfactor2=cross.structure.getDeutStructure(kin2,cross.electron,nucqcd::mass_d-Erprime,1,0.);
  if((abs(structfactor2)<1E-09)||std::isnan(structfactor2)||std::isinf(structfactor2)) {result[0]=result[1]=result[2]=result[3]=0.; return; }
  double ResTandL2, ResTT2, ResTL2;
  cross.structure.getResponses(kin2,cross.electron,ResTandL2,ResTT2,ResTL2,nucqcd::mass_d-Erprime);
  if((abs(ResTandL2)<1E-09)||std::isnan(ResTandL2)||std::isinf(ResTandL2)) {result[0]=result[1]=result[2]=result[3]=0.; return; }
  res_result[0]=res_result[1]=res_result[2]=res_result[3]=prnorm*prnorm
      /(abs(kin.GetKlab()-przprime/Erprime*(nucqcd::mass_d+nu))*32.*PI*PI*3.)
		*nucqcd::mass_d/sqrt(4.*(nucqcd::mass_d-Er)*Er*(nucqcd::mass_d-Erprime)*Erprime)*qt;
  res_result[2]*=sqrt(structfactor*structfactor2);
  res_result[3]*=sqrt(structfactor*structfactor2);
  //double t=2.*massr-2.*Er*Erprime+2.*prz*prz+2.*prt*pt*cos(phiprime-phi);
  //t = (ps-ps')^2
  double t=(Er-Erprime)*(Er-Erprime)-(prz-przprime)*(prz-przprime)-qt*qt;
  complex<double> wave2[6];
  nucqcd::Vector3 vecprime(pprime*sinthetaprime*cosphiprime,pprime*sinthetaprime*sinphiprime,przprime);
  for(int i=0;i<6;i++){
    wave2[i] = cross.wf->DeuteronPState((i/2)*2-2, -1, (i%2)*2-1, vecprime);
  }
  complex<double> temp=0.,azztemp=0.;
  for(int i=0;i<6;i++){
    temp+=wave[i]*conj(wave2[i]);
  }
  complex<double> dens1(0.),dens2(0.),dens3(0.),dens4(0.),dens5(0.);
  for(int i=0;i<2;i++){
    dens1+=wave[i]*conj(wave2[i])+wave[4+i]*conj(wave2[4+i])-2.*wave[2+i]*conj(wave2[2+i]);
    dens2+=wave[i]*conj(wave2[2+i])+wave[2+i]*conj(wave2[i])-wave[2+i]*conj(wave2[4+i])-wave[4+i]*conj(wave2[2+i]);
    dens3+=wave[i]*conj(wave2[4+i])+wave[4+i]*conj(wave2[i]);
    dens4+=wave[i]*conj(wave2[2+i])-wave[2+i]*conj(wave2[i])-wave[2+i]*conj(wave2[4+i])+wave[4+i]*conj(wave2[2+i]);
    dens5+=-wave[i]*conj(wave2[4+i])+wave[4+i]*conj(wave2[i]);
  }
  azztemp=
    sqrt(ResTandL*ResTandL2)*dens1*(1.+3.*cos(2.*thetapol))/4.
    +(3./(4.*sqrt(2.))*sin(2.*thetapol)*(dens2+nucqcd::i_unit*dens4)*sqrt(ResTL*ResTL2))
    +3./8.*(1.-cos(2.*thetapol))*(dens3-nucqcd::i_unit*dens5)*sqrt(ResTT*ResTT2);
  cross.sigma=InclusiveCross::sigmaparam(cross.Wxprime2,kin.GetQsquared());
  res_result[0]*= imag(cross.scatter(t)*2.*azztemp)*chi; //factor 2 due to symmetry	
  res_result[2]*= imag(cross.scatter(t)*2.*temp)*chi; //factor 2 due to symmetry	
  cross.sigma=InclusiveCross::sigmaparam(cross.otherWx2,kin.GetQsquared());
  double chi2=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.otherWx2+cross.massr*cross.massr)
	  +pow(cross.massr*cross.massr-cross.otherWx2,2.));
  res_result[1]*=imag(cross.scatter(t)*2.*conj(azztemp))*chi2; //factor 2 due to symmetry
  res_result[3]*=imag(cross.scatter(t)*2.*conj(temp))*chi2; //factor 2 due to symmetry
	  
  result[0]+=res_result[0]; result[1]+= res_result[1];  
  result[2]+=res_result[2]; result[3]+= res_result[3];  
//   if(cross.massr==nucqcd::mass_n) cout << prnorm << " " << costheta << " " << pprime << " " << costhetaprime << " " << t << " " << qt << " " << 
//     sqrt(nucqcd::mass_d*nucqcd::mass_d+cross.massr*cross.massr-Q2+2.*nucqcd::mass_d*(nu-Erprime)-2.*nu*Erprime+qvec*przprime) << " " << result[0] << " " << result[0]/prnorm/prnorm << endl;
  
  return;
  

}

double InclusiveCross::sigmaparam(double W_sq, double Q2){
  /*cout << sqrt(W_sq) << " " << 65/10.*1.8E06/Q2*nucqcd::inv_hbarc*nucqcd::inv_hbarc << " " << (25.3*1.E-06*2.3+53*(sqrt(W_sq>5.76E06?5.76E06:W_sq)-nucqcd::mass_p)*1.E-03)
	/(1.E-05*Q2)*nucqcd::inv_hbarc*nucqcd::inv_hbarc << " " << endl;
  */if(abs(W_sq-1.232*1.232E06)<2.5E5) return 65/10.*1.8E06/Q2*nucqcd::inv_hbarc*nucqcd::inv_hbarc;
  return (25.3*1.E-06*2.3+53*(sqrt(W_sq>5.76E06?5.76E06:W_sq)-nucqcd::mass_p)*1.E-03)
	/(1.E-05*Q2)*nucqcd::inv_hbarc*nucqcd::inv_hbarc;
}



double InclusiveCross::get_prz_res(double pt2, double W_sq, Kinematics2to2 & kin){
//   double Er=sqrt(massr*massr+pt2);
//     przprime = (W_sq-massr*massr-nucqcd::mass_d*nucqcd::mass_d+kin.GetQsquared()-2.*nucqcd::mass_d*kin.GetWlab()
//     + 2.*Er*(nucqcd::mass_d+kin.GetWlab()))/(2.*kin.GetKlab());         
  double A=(W_sq-massr*massr-nucqcd::mass_d*nucqcd::mass_d+kin.GetQsquared()-2.*nucqcd::mass_d*kin.GetWlab())/(-2.*(nucqcd::mass_d+kin.GetWlab()));
  double B= kin.GetKlab()/(nucqcd::mass_d+kin.GetWlab());
  double aa=B*B-1.;
  double bb=2.*A*B;
  double cc=A*A-massr*massr-pt2;
  double discr=bb*bb-4.*aa*cc;
  int check=0;
  double result=-1.E09;
  if(abs(discr)<1.E-09) {result = -bb/(2.*aa);}
  if(discr>0.){
    double p1 = (-bb+sqrt(discr))/(2.*aa);
    double Er=sqrt(massr*massr+pt2+p1*p1);
    if(SIGN(A+B*p1)==1){check++; result=p1;}
    double p2 = (-bb-sqrt(discr))/(2.*aa);
    double Er2=sqrt(massr*massr+pt2+p2*p2);
    if(SIGN(A+B*p2)==1){check++; result=p2;}
//     cout << check << " " << A+B*p1 << " " << A+B*p2 << " " << Er << " " << Er2 << " " << p1 << " " << p2 << endl;
    if(check==2) result=p1; //other one is too big to give physical results....
  }
  return result;
}
double InclusiveCross::get_prz_res(double pt2, double W_sq, double Q2, double nu, double qvec){
  double A=(W_sq-massr*massr-nucqcd::mass_d*nucqcd::mass_d+Q2-2.*nucqcd::mass_d*nu)/(-2.*(nucqcd::mass_d+nu));
  double B= qvec/(nucqcd::mass_d+nu);
  double aa=B*B-1.;
  double bb=2.*A*B;
  double cc=A*A-massr*massr-pt2;
  double discr=bb*bb-4.*aa*cc;
  int check=0;
  double result=-1.E09;
  if(abs(discr)<1.E-09) {result = -bb/(2.*aa);}
  if(discr>0.){
    double p1 = (-bb+sqrt(discr))/(2.*aa);
    double Er=sqrt(massr*massr+pt2+p1*p1);
    if(SIGN(A+B*p1)==1){check++; result=p1;}
    double p2 = (-bb-sqrt(discr))/(2.*aa);
    double Er2=sqrt(massr*massr+pt2+p2*p2);
    if(SIGN(A+B*p2)==1){check++; result=p2;}
//     cout << check << " " << A+B*p1 << " " << A+B*p2 << " " << Er << " " << Er2 << " " << p1 << " " << p2 << endl;
    if(check==2) result=p1; //other one is too big to give physical results....
  }
  return result;
}




complex<double> InclusiveCross::scatter(double t){
  return sigma*(nucqcd::i_unit+epsilon)*exp(beta*t/2.); 
}

}  // namespace nucqcd



