/*
 * InclusiveCross_Off.cpp
 * InclusiveCross: the FSI cross sections with off-shell effects
 * Part of the implementation of the class(es) of InclusiveCross.cpp, split from it in 2026-11 (the functions were moved verbatim).
 */

#include <DIS/InclusiveCross.hpp>
#include <Tools/Core/Utilfunctions.hpp>
#include <Tools/Core/AuxFunction.hpp>
namespace nucqcd {
using namespace std;

void InclusiveCross::calc_F2DincFSI_off(double &fsi1, double &fsi2, double Q2,double x){
  
  fsi1=fsi2=0.;
  double Wmax=massi;
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  double nu=Q2/(2.*massi*x);
  for(int i=0;i<1000;i++){
    double W=sqrt(-Q2+nucqcd::mass_d*nucqcd::mass_d+2.*nucqcd::mass_d*nu+massr*massr-2.*sqrt(massr*massr+i*i)*(nu+nucqcd::mass_d)+2.*qvec*i);
    if(W>Wmax) Wmax=W;
  }
//   cout << Wmax <<endl;
  
  numint::array<double,4> lower = {{0.,massi,0.,0.}};
  numint::array<double,4> upper = {{1.E03,Wmax,1.E03,2.*PI}};
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,4> &xv, numint::vector_d &out) { InclusiveCross::FSI_int_off(out,xv[0],xv[1],xv[2],xv[3],*this,Q2,x,0.,cur_it,cur_it2); };
  auto mdf = numint::make_mdfunction<numint::vector_d,4>(integrand);
  numint::vector_d ret(2,0.);
  for(size_t it=0; it<resonances.size(); it++){
    cur_it=it;
    /*for(size_t it2=0; it2<resonances.size(); it2++)*/{
      cur_it2=it;
      int res=90;
      unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
      res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E03,6E04,ret,count,0);
    //   cout << res << " " << count << endl;
      fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
      fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
    }
  }
  return;
}


void InclusiveCross::FSI_int_off(numint::vector_d & result, double prt, double W, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x, double thetapol, size_t itt, size_t itt2){
			
  result=numint::vector_d(2,0.);
  if((qt<1.E-03)||(prt<1.E-03)) { result[0]=result[1]=0.; return;}
  
  //photon kinematics
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.massi*x),2.));
  double nu=Q2/(2.*cross.massi*x);

  double sinqphi,cosqphi;
  sincos(qphi,&sinqphi,&cosqphi);
  double pt=sqrt(prt*prt+qt*qt-2.*prt*qt*cosqphi);  
  double cosphiprime = (prt-qt*cosqphi)/pt;
  double sinphiprime = -qt*sinqphi/pt;
  if(pt<1.E-03){
    pt=0.;
    cosphiprime=1.;
    sinphiprime=0.;
  }
  
  //1st vertex structure function part.  On-shell with W!!!
  double prz=cross.get_prz_res(prt*prt,W*W,Q2,nu,qvec); //on-shell value for structure functions!! 1st vertex
  if(abs(prz+1.E09)<1.E-02){result[0]=result[1]=0.; return;}
  double prnorm=sqrt(prt*prt+prz*prz);
  double Er=sqrt(cross.massr*cross.massr+prnorm*prnorm);
  double xprime = Q2/(2.*((nucqcd::mass_d-Er)*nu+prz*qvec) -cross.massi*cross.massi+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm);
  if(xprime>1){result[1]=result[0]=0.;return;}
  Kinematics2to2 kin(nucqcd::mass_d,cross.massr,W,"qsquared:wlab:pklab",Q2,nu,prnorm);
  double structfactor=cross.structure.getInclStructure_off(kin,W*W,nucqcd::mass_d-Er);
  if((abs(structfactor)<1E-09)||std::isnan(structfactor)||std::isinf(structfactor)) {result[0]=result[1]=0.; return; }
  //no phi integration, symmetry is already used in getInclStructure()

  //2nd vertex structure function part.  On-shell with W!!!
  double przprime=cross.get_prz_res(pt*pt,W*W,Q2,nu,qvec);//on-shell value for structure functions!! 2nd vertex
  if(abs(przprime+1.E09)<1.E-02){result[0]=result[1]=0.; return;}
  double pprime = sqrt(pt*pt+przprime*przprime);
  double Erprime=sqrt(cross.massr*cross.massr+pprime*pprime);
  xprime=Q2/(2.*((nucqcd::mass_d-Erprime)*nu+przprime*qvec)-cross.massi*cross.massi+pow(nucqcd::mass_d-Erprime,2.)-pprime*pprime);
  if(xprime>1) {result[0]=result[1]=0.; return;}
  Kinematics2to2 kin2(nucqcd::mass_d,cross.massr,W,"qsquared:wlab:pklab",Q2,nu,pprime);
  double structfactor2=cross.structure.getInclStructure_off(kin2,W*W,nucqcd::mass_d-Erprime);
  if((abs(structfactor2)<1E-09)||std::isnan(structfactor2)||std::isinf(structfactor2)) {result[0]=result[1]=0.; return; }
  
  
  
  //off-shell wave function first vertex (on-shell tilde)
  cross.Wxprime2=cross.resonances[itt]*cross.resonances[itt];
  double prztilde=cross.get_prz_res(prt*prt,cross.Wxprime2,Q2,nu,qvec); //"on-shell" prop value (needed in wf evaluation)
  if(abs(prztilde+1.E09)<1.E-02){result[0]=result[1]=0.; return;}
  double prnormtilde=sqrt(prt*prt+prztilde*prztilde);
  double Ertilde=sqrt(cross.massr*cross.massr+prnormtilde*prnormtilde);
  if((Ertilde>nucqcd::mass_d)){result[1]=result[0]=0.;return;}
  double costhetatilde=prztilde/prnormtilde;
  
  complex<double> wave[6];
  for(int i=0;i<6;i++){
    wave[i] = cross.wf->DeuteronPStateOff((i/4)*2-2, ((i/2)%2)*2-1, (i%2)*2-1, 
		nucqcd::Vector3(prnormtilde*sqrt(1.-costhetatilde*costhetatilde),0.,prnormtilde*costhetatilde)); 
  }

  //off-shell wave function second vertex (on-shell tilde)
  cross.otherWx2=cross.resonances[itt2]*cross.resonances[itt2];
  double prztildeprime=cross.get_prz_res(pt*pt,cross.otherWx2,Q2,nu,qvec);
  if(abs(prztildeprime+1.E09)<1.E-02){result[0]=result[1]=0.; return;}
  double ptildeprime = sqrt(pt*pt+prztildeprime*prztildeprime);
  double costhetatildeprime=prztildeprime/ptildeprime;
  double sinthetatildeprime=pt/ptildeprime;
  if(ptildeprime<1.E-03) {costhetatildeprime=1.;sinthetatildeprime=0.;}
  double Ertildeprime=sqrt(cross.massr*cross.massr+ptildeprime*ptildeprime);
  if((Ertildeprime>nucqcd::mass_d)) {result[0]=result[1]=0.; return;}
  
  complex<double> wave2[6];
  for(int i=0;i<6;i++){
    wave2[i] = -cross.wf->DeuteronPStateOff((i/4)*2-2, ((i/2)%2)*2-1, (i%2)*2-1, 
      nucqcd::Vector3(ptildeprime*sinthetatildeprime*cosphiprime,ptildeprime*sinthetatildeprime*sinphiprime,prztildeprime));
  }
  complex<double> temp=0.;
  for(int i=0;i<6;i++){
    temp+=wave[i]*conj(wave2[i]);
  }

  result[0]=result[1]=prt*W*sqrt(structfactor*structfactor2)/(abs(qvec-prztilde/Ertilde*(nucqcd::mass_d+nu))
			*abs(qvec-prztildeprime/Ertildeprime*(nucqcd::mass_d+nu))*32.*PI*PI*3.)
		      *nucqcd::mass_d/sqrt(4.*(nucqcd::mass_d-Ertilde)*Ertilde*(nucqcd::mass_d-Ertildeprime)*Ertildeprime)*qt;
		      
  //t = (ps-ps')^2
  double t=(Er-Erprime)*(Er-Erprime)-(prz-przprime)*(prz-przprime)-qt*qt;
  
  double offshellness=0.;
  if(cross.offshellset==0){
    double massdiff=(nucqcd::mass_d-Erprime)*(nucqcd::mass_d-Erprime)-pprime*pprime-cross.massi*cross.massi
      +2.*kin.GetWlab()*(nucqcd::mass_d-Erprime-cross.massi)+2.*kin.GetKlab()*prztildeprime;
    offshellness=exp(cross.beta*massdiff);
  }
  if(cross.offshellset==1) {
    double onshellm=-kin.GetQsquared()+cross.massi*cross.massi+2.*kin.GetWlab()*cross.massi;
    offshellness=pow(cross.lambda*cross.lambda-onshellm,2.)/(pow(cross.Wxprime2-onshellm,2.)+pow(cross.lambda*cross.lambda-onshellm,2.));
  }
  if(cross.offshellset==2){
    cross.betaoff=16.8*1.E-06;
    offshellness=0.;//exp((cross.betaoff-cross.beta)*t/2.);
  }
  if(cross.offshellset==3){
    cross.betaoff=16.8*1.E-06;
    offshellness=exp(-cross.beta*abs(W*W-cross.Wxprime2)/2.);
  }
  if(cross.offshellset==4){
    offshellness=1.;
  }
  
  double chi=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.Wxprime2+cross.massr*cross.massr)
		+pow(cross.massr*cross.massr-cross.Wxprime2,2.));
  cross.sigma=InclusiveCross::sigmaparam(cross.Wxprime2,kin.GetQsquared());
  result[0]*= offshellness*imag(cross.scatter(t)*2.*temp)*chi; //factor 2 due to symmetry
	
// 	if(std::isnan(result[0])) cout << offshellness << " " << chi << " " << cross.scatter(t) << " " << sqrt(nucqcd::mass_d/(2.*(nucqcd::mass_d-Erprime)*Erprime)) << endl;
//   if(std::isnan(result[0])) cout << kin.GetS() << " " << kin2.GetS() << " " << pow(cross.massr+sqrt(cross.Wxprime2),2.) <<  " " << kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.Wxprime2+cross.massr*cross.massr)
//     +pow(cross.massr*cross.massr-cross.Wxprime2,2.) << endl;
	cross.sigma=InclusiveCross::sigmaparam(cross.otherWx2,kin.GetQsquared());
  double chi2=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.otherWx2+cross.massr*cross.massr)
    +pow(cross.massr*cross.massr-cross.otherWx2,2.));
  result[1]*=offshellness*imag(cross.scatter(t)*2.*conj(temp))*chi2; //factor 2 due to symmetry

}


void InclusiveCross::calc_AzzincFSI_off(double &azz1, double &azz2, double &fsi1, double &fsi2, double Q2,double x, double thetapol){
  
  azz1=azz2=fsi1=fsi2=0.;
  double Wmax=massi;
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  double nu=Q2/(2.*massi*x);
  for(int i=0;i<1000;i++){
    double W=sqrt(-Q2+nucqcd::mass_d*nucqcd::mass_d+2.*nucqcd::mass_d*nu+massr*massr-2.*sqrt(massr*massr+i*i)*(nu+nucqcd::mass_d)+2.*qvec*i);
    if(W>Wmax) Wmax=W;
  }
//   cout << Wmax <<endl;
  
  numint::array<double,4> lower = {{0.,massi,0.,0.}};
  numint::array<double,4> upper = {{1.E03,Wmax,1.E03,2.*PI}};
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,4> &xv, numint::vector_d &out) { InclusiveCross::AzzFSI_int_off(out,xv[0],xv[1],xv[2],xv[3],*this,Q2,x,thetapol,cur_it,cur_it2); };
  auto mdf = numint::make_mdfunction<numint::vector_d,4>(integrand);
  numint::vector_d ret(4,0.);
  for(size_t it=0; it<resonances.size(); it++){
    cur_it=it;
    /*for(size_t it2=0; it2<resonances.size(); it2++)*/{
      cur_it2=it;
      int res=90;
      unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
      res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E03,6E04,ret,count,0);
    //   cout << res << " " << count << endl;
      azz1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
      azz2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
      fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[2];
      fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[3];
    }
  }
  return;
}


void InclusiveCross::AzzFSI_int_off(numint::vector_d & result, double prt, double W, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x, double thetapol, size_t itt, size_t itt2){
			
  result=numint::vector_d(4,0.);
  if((qt<1.E-03)||(prt<1.E-03)) { result[0]=result[1]=result[2]=result[3]=0.; return;}
  
  //photon kinematics
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.massi*x),2.));
  double nu=Q2/(2.*cross.massi*x);

  double sinqphi,cosqphi;
  sincos(qphi,&sinqphi,&cosqphi);
  double pt=sqrt(prt*prt+qt*qt-2.*prt*qt*cosqphi);  
  double cosphiprime = (prt-qt*cosqphi)/pt;
  double sinphiprime = -qt*sinqphi/pt;
  if(pt<1.E-03){
    pt=0.;
    cosphiprime=1.;
    sinphiprime=0.;
  }
  
  //1st vertex structure function part.  On-shell with W!!!
  double prz=cross.get_prz_res(prt*prt,W*W,Q2,nu,qvec); //on-shell value for structure functions!! 1st vertex
  if(abs(prz+1.E09)<1.E-02){result[0]=result[1]=result[2]=result[3]=0.; return;}
  double prnorm=sqrt(prt*prt+prz*prz);
  double Er=sqrt(cross.massr*cross.massr+prnorm*prnorm);
  double xprime = Q2/(2.*((nucqcd::mass_d-Er)*nu+prz*qvec) -cross.massi*cross.massi+pow(nucqcd::mass_d-Er,2.)-prnorm*prnorm);
  if(xprime>1){result[1]=result[0]=0.;return;}
  Kinematics2to2 kin(nucqcd::mass_d,cross.massr,W,"qsquared:wlab:pklab",Q2,nu,prnorm);
  double structfactor=cross.structure.getavgStructure_off(kin,cross.electron,W*W,nucqcd::mass_d-Er);
  if((abs(structfactor)<1E-09)||std::isnan(structfactor)||std::isinf(structfactor)) {result[0]=result[1]=result[2]=result[3]=0.; return; }
  double ResTandL, ResTT, ResTL;
  cross.structure.getResponses_off(kin,cross.electron,W*W,ResTandL,ResTT,ResTL,nucqcd::mass_d-Er);
  if((abs(ResTandL)<1E-09)||std::isnan(ResTandL)||std::isinf(ResTandL)) {result[0]=result[1]=result[2]=result[3]=0.; return; }
  //no phi integration, symmetry is already used in getInclStructure()

  //2nd vertex structure function part.  On-shell with W!!!
  double przprime=cross.get_prz_res(pt*pt,W*W,Q2,nu,qvec);//on-shell value for structure functions!! 2nd vertex
  if(abs(przprime+1.E09)<1.E-02){result[0]=result[1]=result[2]=result[3]=0.; return;}
  double pprime = sqrt(pt*pt+przprime*przprime);
  double Erprime=sqrt(cross.massr*cross.massr+pprime*pprime);
  xprime=Q2/(2.*((nucqcd::mass_d-Erprime)*nu+przprime*qvec)-cross.massi*cross.massi+pow(nucqcd::mass_d-Erprime,2.)-pprime*pprime);
  if(xprime>1) {result[0]=result[1]=result[2]=result[3]=0.; return;}
  Kinematics2to2 kin2(nucqcd::mass_d,cross.massr,W,"qsquared:wlab:pklab",Q2,nu,pprime);
  double structfactor2=cross.structure.getavgStructure_off(kin2,cross.electron,W*W,nucqcd::mass_d-Erprime);
  if((abs(structfactor2)<1E-09)||std::isnan(structfactor2)||std::isinf(structfactor2)) {result[0]=result[1]=result[2]=result[3]=0.; return; }
  double ResTandL2, ResTT2, ResTL2;
  cross.structure.getResponses_off(kin2,cross.electron,W*W,ResTandL2,ResTT2,ResTL2,nucqcd::mass_d-Erprime);
  if((abs(ResTandL2)<1E-09)||std::isnan(ResTandL2)||std::isinf(ResTandL2)) {result[0]=result[1]=result[2]=result[3]=0.; return; }

  
  
  //off-shell wave function first vertex (on-shell tilde)
  cross.Wxprime2=cross.resonances[itt]*cross.resonances[itt];
  double prztilde=cross.get_prz_res(prt*prt,cross.Wxprime2,Q2,nu,qvec); //"on-shell" prop value (needed in wf evaluation)
  if(abs(prztilde+1.E09)<1.E-02){result[0]=result[1]=result[2]=result[3]=0.; return;}
  double prnormtilde=sqrt(prt*prt+prztilde*prztilde);
  double Ertilde=sqrt(cross.massr*cross.massr+prnormtilde*prnormtilde);
  if((Ertilde>nucqcd::mass_d)){result[1]=result[0]=0.;return;}
  double costhetatilde=prztilde/prnormtilde;
  
  complex<double> wave[6];
  for(int i=0;i<6;i++){
    wave[i] = cross.wf->DeuteronPStateOff((i/2)*2-2, -1, (i%2)*2-1, 
		nucqcd::Vector3(prnormtilde*sqrt(1.-costhetatilde*costhetatilde),0.,prnormtilde*costhetatilde)); 
  }

  //off-shell wave function second vertex (on-shell tilde)
  cross.otherWx2=cross.resonances[itt2]*cross.resonances[itt2];
  double prztildeprime=cross.get_prz_res(pt*pt,cross.otherWx2,Q2,nu,qvec);
  if(abs(prztildeprime+1.E09)<1.E-02){result[0]=result[1]=result[2]=result[3]=0.; return;}
  double ptildeprime = sqrt(pt*pt+prztildeprime*prztildeprime);
  double costhetatildeprime=prztildeprime/ptildeprime;
  double sinthetatildeprime=pt/ptildeprime;
  if(ptildeprime<1.E-03) {costhetatildeprime=1.;sinthetatildeprime=0.;}
  double Ertildeprime=sqrt(cross.massr*cross.massr+ptildeprime*ptildeprime);
  if((Ertildeprime>nucqcd::mass_d)) {result[0]=result[1]=result[2]=result[3]=0.; return;}
  
  complex<double> wave2[6];
  for(int i=0;i<6;i++){
    wave2[i] = -cross.wf->DeuteronPStateOff((i/2)*2-2, -1, (i%2)*2-1, 
      nucqcd::Vector3(ptildeprime*sinthetatildeprime*cosphiprime,ptildeprime*sinthetatildeprime*sinphiprime,prztildeprime));
  }
  complex<double> temp=0.,azz=0.;
  for(int i=0;i<6;i++){
//     azz+=(((i/4)*2-2)==0?-2.:1.)*wave[i]*conj(wave2[i]);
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
  azz=
    sqrt(ResTandL*ResTandL2)*dens1*(1.+3.*cos(2.*thetapol))/4.
    +(3./(4.*sqrt(2.))*sin(2.*thetapol)*(dens2+nucqcd::i_unit*dens4)*sqrt(ResTL*ResTL2))
    +3./8.*(1.-cos(2.*thetapol))*(dens3-nucqcd::i_unit*dens5)*sqrt(ResTT*ResTT2);

  result[0]=result[1]=result[2]=result[3]=prt*W/(abs(qvec-prztilde/Ertilde*(nucqcd::mass_d+nu))
			*abs(qvec-prztildeprime/Ertildeprime*(nucqcd::mass_d+nu))*32.*PI*PI*3.)
		      *nucqcd::mass_d/sqrt(4.*(nucqcd::mass_d-Ertilde)*Ertilde*(nucqcd::mass_d-Ertildeprime)*Ertildeprime)*qt;
		      
  //t = (ps-ps')^2
  double t=(Er-Erprime)*(Er-Erprime)-(prz-przprime)*(prz-przprime)-qt*qt;
  
  double offshellness=0.;
  if(cross.offshellset==0){
    double massdiff=(nucqcd::mass_d-Erprime)*(nucqcd::mass_d-Erprime)-pprime*pprime-cross.massi*cross.massi
      +2.*kin.GetWlab()*(nucqcd::mass_d-Erprime-cross.massi)+2.*kin.GetKlab()*prztildeprime;
    offshellness=exp(cross.beta*massdiff);
  }
  if(cross.offshellset==1) {
    double onshellm=-kin.GetQsquared()+cross.massi*cross.massi+2.*kin.GetWlab()*cross.massi;
    offshellness=pow(cross.lambda*cross.lambda-onshellm,2.)/(pow(cross.Wxprime2-onshellm,2.)+pow(cross.lambda*cross.lambda-onshellm,2.));
  }
  if(cross.offshellset==2){
    cross.betaoff=16.8*1.E-06;
    offshellness=0.;//exp((cross.betaoff-cross.beta)*t/2.);
  }
  if(cross.offshellset==3){
    cross.betaoff=16.8*1.E-06;
    offshellness=exp(-cross.beta*abs(W*W-cross.Wxprime2)/2.);
  }
  if(cross.offshellset==4){
    offshellness=1.;
  }
  
  double chi=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.Wxprime2+cross.massr*cross.massr)
		+pow(cross.massr*cross.massr-cross.Wxprime2,2.));
  cross.sigma=InclusiveCross::sigmaparam(cross.Wxprime2,kin.GetQsquared());
  result[0]*= offshellness*imag(cross.scatter(t)*2.*azz)*chi; //factor 2 due to symmetry
  result[2]*= offshellness*imag(cross.scatter(t)*2.*temp*sqrt(structfactor*structfactor2))*chi; //factor 2 due to symmetry
	
// 	if(std::isnan(result[0])) cout << offshellness << " " << chi << " " << cross.scatter(t) << " " << sqrt(nucqcd::mass_d/(2.*(nucqcd::mass_d-Erprime)*Erprime)) << endl;
//   if(std::isnan(result[0])) cout << kin.GetS() << " " << kin2.GetS() << " " << pow(cross.massr+sqrt(cross.Wxprime2),2.) <<  " " << kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.Wxprime2+cross.massr*cross.massr)
//     +pow(cross.massr*cross.massr-cross.Wxprime2,2.) << endl;
	cross.sigma=InclusiveCross::sigmaparam(cross.otherWx2,kin.GetQsquared());
  double chi2=sqrt(kin.GetS()*kin.GetS()-2.*kin.GetS()*(cross.otherWx2+cross.massr*cross.massr)
    +pow(cross.massr*cross.massr-cross.otherWx2,2.));
  result[1]*=offshellness*imag(cross.scatter(t)*2.*conj(azz))*chi2; //factor 2 due to symmetry
  result[3]*=offshellness*imag(cross.scatter(t)*2.*conj(temp)*sqrt(structfactor*structfactor2))*chi2; //factor 2 due to symmetry

}



}  // namespace nucqcd
