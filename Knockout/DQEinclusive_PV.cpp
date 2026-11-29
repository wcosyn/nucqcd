/*
 * DQEinclusive_PV.cpp
 * DQEinclusive: the principal-value (PV) parts of the FSI cross section
 * Part of the implementation of the class(es) of DQEinclusive.cpp, split from it in 2026-11 (the functions were moved verbatim).
 */

#include <Knockout/DQEinclusive.hpp>
#include <Integrator/numint/cube.hpp>
#include <Tools/Core/Utilfunctions.hpp>
#include <Tools/Core/AuxFunction.hpp>
#include <gsl/gsl_poly.h>
#include <Tools/Core/Spinor.hpp>
#include <Tools/Core/FourVector.hpp>
#include <Tools/Core/Vector3.hpp>
#include <Glauber/FastParticle.hpp>
#include <cassert>
#include <gsl/gsl_integration.h>
namespace nucqcd {
using namespace std;

void DQEinclusive::calc_CrossincFSI_PVoff(double &fsi1_off, double &fsi2_off, double Q2,double x, 
				  int current, int integrator, int maxEval){
  
  double nu=Q2/(x*2.*nucqcd::mass_p);
  ffactorseq=new NucleonEMOperator(Q2,proton,ffparam);
  ffactorsdiff=new NucleonEMOperator(Q2,!proton,ffparam);
  //first we perform the regular 4d integration, inside we do the PV integrations.
  
  minpcm=1.E03;
  numint::array<double,3> lower = {{0.,0.,0.}};
  numint::array<double,3> upper = {{0.7E03,0.7E03,2.*PI}};
  double tanhalfth2=electron.GetTan2HalfAngle(Q2,nu);
  double thetapol=0.; //not used by FSI_PV (was left uninitialised in the old Ftor_FSI)
  auto integrand = [&](const numint::array<double,3> &xv, numint::vector_d &out) {
    DQEinclusive::FSI_PV(out, xv[0], xv[1], xv[2], *this, Q2, x, current, tanhalfth2, true, thetapol);
  };
  auto mdf = numint::make_mdfunction<numint::vector_d,3>(integrand);
  numint::vector_d ret(4,0.);
  numint::vector_d error(4,0.);
  numint::vector_d prob(4,0.);
  int res=90;
  unsigned ccount=0;
  int count=0;
  int fail=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
  switch(integrator){
    case(0):{  //numint adaptive cubature from MIT lib
      res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E01,maxEval,ret,ccount,0);
      break;
    }
//     case(1):{ //cuhre cubature from cuba lib
//       int nvec=1;
//       int flags=0x00;
//       int key=11;
//       char statefile[] = {""};
//       int nregions =0;
//       numint::cuhre(mdf,lower,upper,nvec,1.E-08,nucqcd::integration_prec,flags,1E03,2E04,key,statefile,nregions,count,fail,ret,error,prob);
//       break;
//     }
//     case(2):{ //suave MC from cuba lib
//       int nvec=1;
//       int flags = 0x00;
//       int seed = rand();
//       int nnew = 5000;
//       double flatness = 0.25;
//       char statefile[] = {""};
//       
//       // **** OUTPUT VARIABLES ****** //
//       int nregions    = 0;
//       numint::suave(mdf,lower,upper,nvec,1.E-08,nucqcd::integration_prec,flags,seed,1E03,2E04,nnew,flatness,
// 		    statefile,nregions,count,fail,ret,error,prob);
//       break;
//     }
//     case(3):{ //vegas MC from cuba lib
//       int nvec = 1;// unless you know what SIMD is leave this 1
//       int flags = 0x00;
//       int seed = rand();
//       int nstart = 100;
//       int nincrease = 1000;
//       int nbatch = 5000;
//       int gridno = 0;
//       char statefile[] = {""};
//       // **** OUTPUT VARIABLES ****** //
//       numint::vegas(mdf,lower,upper,nvec,1.E-08,nucqcd::integration_prec,flags,seed,
// 				1E03,2E04,nstart,nincrease,nbatch,gridno,
// 				statefile,count,fail,ret,error,prob);
//       break;
//     }
//     case(4):{ //divonne MC from cuba lib
// 	// **** INPUT VARIABLES ****** //
// 	int nvec = 1; // unless you know what SIMD is leave this 1
// 	int flags = 0x00;
// 	int seed  = rand();
// 	int key1 = 1;
// 	int key2 = 1;
// 	int key3 = 1;
// 	int maxpass = 50 ;
// 	double border = 0.;
// 	double maxchisq = 5;
// 	double mindeviation = 0.1;
// 	int ngiven = 0;
// 	int ldxgiven = 0;
// 	double* xgiven = NULL;
// 	int nextra = 0;
// 	peakfinder_t peakfinder = 0;
// 	char statefile[] = {""};
// 	
// 	// **** OUTPUT VARIABLES ****** //
// 	int nregions=0;
// 	numint::divonne(mdf,lower,upper,nvec,
// 		1.E-05,nucqcd::integration_prec,flags,seed,
// 		1E03,2E04,key1,key2,key3,
// 		maxpass,border,maxchisq,mindeviation,
// 		ngiven,ldxgiven,xgiven,nextra,peakfinder,
// 		statefile,nregions,count,fail,
// 		ret,error,prob);
// 	break;
//     }
    default:{
      cerr << "integrator not supported" << endl;
      assert(1==0);
    }
  }
//     cout << "fsi " << res << " " << count << endl;
  double sigmamott=nucqcd::alpha_em*nucqcd::alpha_em*(1+electron.GetCosScatterAngle(Q2,nu))/
    (2.*pow(electron.GetBeamEnergy(Q2,nu)*(1-electron.GetCosScatterAngle(Q2,nu)),2.))*nucqcd::hbarc*nucqcd::hbarc*1.E07;
  fsi1_off= 2.*PI/3./nucqcd::mass_d*1.E03/(64.*PI*PI*PI)*ret[0]*sigmamott;
  fsi2_off= 2.*PI/3./nucqcd::mass_d*1.E03/(64.*PI*PI*PI)*ret[1]*sigmamott;

  
  delete ffactorseq;
  delete ffactorsdiff;
  
  return;
}

void DQEinclusive::FSI_PV(numint::vector_d & result, double pperp1, double qt, 
		      double qphi, DQEinclusive& cross, double Q2, double x, int current, double tanhalfth2, bool nopt, double thetapol){
  
  double phi1=0.;
  result=numint::vector_d(2,0.);
  if(pperp1<1.E-03||qt<1.E-03) { result[0]=result[1]=0.; return;}
  double cosphi1, sinphi1;
  sincos(phi1,&sinphi1,&cosphi1);
  double cosqphi, sinqphi;
  sincos(qphi,&sinqphi,&cosqphi);
  vector<double> prz1, prz2;
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.massi*x),2.));
  double nu=Q2/(2.*cross.massi*x);
  double s=(nucqcd::mass_d+nu)*(nucqcd::mass_d+nu)-qvec*qvec;
  double pcm=sqrt(s/4.-nucqcd::mass_p*nucqcd::mass_p);
  if(pcm<cross.minpcm) cross.minpcm=pcm;
  double chi=sqrt(s)*pcm*2.;
  FastParticle rescatter(0,0,pcm,0.,0.,Q2,0.,1.,1.,"");

  double pperp2=sqrt(pow(pperp1+qt*cosqphi,2.)+pow(qt*sinqphi,2.));

  Ftor_PV pvint;
  pvint.cross=&cross;
  pvint.Q2 = Q2;
  pvint.x = x;
  pvint.tanhalfth2 = tanhalfth2;
  pvint.current = current;
  pvint.cosqphi=cosqphi;
  pvint.sinqphi=sinqphi;
  pvint.cosphi1=cosphi1;
  pvint.sinphi1=sinphi1;
  pvint.pperp1=pperp1;
  pvint.pperp2=pperp2;
  pvint.qt=qt;
  pvint.qvec=qvec;
  pvint.nu=nu;
  pvint.rescatter=&rescatter;
  pvint.f=DQEinclusive::FSI_intPV;
  
  cross.get_prz(prz1,nopt?0.:pperp1,Q2,nu,qvec);
  cross.get_prz(prz2,nopt?0.:pperp2,Q2,nu,qvec);
  cout << prz1.size() << " " << prz2.size() << " ";
  for(size_t i=0;i<prz1.size();i++) cout << prz1[i] << " ";
  for(size_t i=0;i<prz2.size();i++) cout << prz2[i] << " ";
  cout << (-nucqcd::mass_d*nucqcd::mass_d+Q2-2.*nucqcd::mass_d*nu+2.*(nucqcd::mass_d+nu)*cross.getMassr())/2./qvec << endl;
  
  if(cross.get_prz(prz1,nopt?0.:pperp1,Q2,nu,qvec)){ //prz evaluation is performed!!
    if(cross.get_prz(prz2,nopt?0.:pperp2,Q2,nu,qvec)){ //prz evaluation is performed!!
      pvint.prz2poles = prz2;
      for(size_t it1=0;it1<prz1.size();it1++){      
	for(int crossed=1;crossed<=1;crossed++){
	  pvint.crossed=bool(crossed);
	  gsl_integration_workspace * w 
	  = gsl_integration_workspace_alloc (1E6);
	  double res, error;
	  gsl_function F1;
	  F1.function = &PV_int1;
	  F1.params = &pvint;
	  gsl_integration_qawc (&F1, -700., 700., prz1[it1], 1.e-08, nucqcd::integration_prec, 1E3,
				w, &res, &error); 
	  if(!crossed) result[0]+=res;
	  else result[1]+=res;
	  gsl_integration_workspace_free (w);

	}
      }
    }
  }
  result[0]*=chi*qt*pperp1;
  result[1]*=chi*qt*pperp1;
  cout << pperp1 << " " << qt << " " << qphi << " " << result[0] << " " << result[1] << endl;
}

double DQEinclusive::PV_int1(double pz1, void * params){
  

  Ftor_PV pvint = *(Ftor_PV *) params;
  pvint.var1=pz1;
  double res=0.;
  for(size_t it2=0;it2<pvint.prz2poles.size();it2++){ 
    gsl_integration_workspace * w2 
      = gsl_integration_workspace_alloc (1E6);

    double result, error;
    gsl_function F2;
    F2.function = &Ftor_PV::exec;
    F2.params = &pvint;
    gsl_integration_qawc (&F2, -700., 700.,pvint.prz2poles[it2] , 1.e-08, nucqcd::integration_prec, 1E3,
			  w2, &result, &error); 
    res+=result;
    gsl_integration_workspace_free (w2);
  }
  return res;
  
}



double DQEinclusive::FSI_intPV(double pz1, double pz2, double pperp1, double pperp2, double qt, double cosphi1, 
			       double sinphi1, double cosqphi, double sinqphi,
			       DQEinclusive& cross, double Q2, double x, double tanhalfth2, double qvec, double nu, int current, bool crossed,
			       FastParticle &rescatter
			      ){
  complex<double>result=0.;

  double prnorm=sqrt(pperp1*pperp1+pz1*pz1);
  double Ernorm=sqrt(pperp1*pperp1+pz1*pz1+cross.getMassr()*cross.getMassr());
  if(Ernorm<nucqcd::mass_d-200.){
    FourVector<double> q(nu,0.,0.,qvec);
    
    //direct term
    FourVector<double> pi1(nucqcd::mass_d-Ernorm,-pperp1*cosphi1,-pperp1*sinphi1,-pz1); //pi=pD-ps
    FourVector<double> pn1=pi1+q;  //pn1=pi+q
    GammaStructure J0 = cross.getFFactorseq()->getCC(current, q, pi1, pn1)*polVector0;
    GammaStructure Jplus = cross.getFFactorseq()->getCC(current, q, pi1, pn1)*polVectorPlus;
    GammaStructure Jmin = cross.getFFactorseq()->getCC(current, q, pi1, pn1)*polVectorMin;
    
    Matrix<1,4> un1_down=Spinor::Bar(Spinor(pn1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass));
    Matrix<1,4> un1_up=Spinor::Bar(Spinor(pn1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass));
    Spinor ui1_down(pi1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass);
    Spinor ui1_up(pi1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass);
  
    double Erprimenorm=sqrt(pperp2*pperp2+pz2*pz2+cross.getMassr()*cross.getMassr());
    if(Erprimenorm<nucqcd::mass_d-200.){

      FourVector<double> pi2(nucqcd::mass_d-Erprimenorm,-pperp1*cosphi1-qt*cosqphi,-qt*sinqphi,-pz2); //pi2=pD-ps1+qt
      FourVector<double> pn2=pi2+q; //pn2=pi2+q
      if(crossed) {pi2[1]*=-1.;pi2[2]*=-1.;pn2[1]*=-1.;pn2[2]*=-1.;} //transverse components opposite for crossed term
      double t=pow(Ernorm-Erprimenorm,2.)-pow(pz1-pz2,2.)-qt*qt;

      complex<double> rescatt = rescatter.scatter(t,0);

      //direct term
      GammaStructure J0prime = cross.getFFactorseq()->getCC(current, q, pi2, pn2)*polVector0;
      GammaStructure Jplusprime = cross.getFFactorseq()->getCC(current, q, pi2, pn2)*polVectorPlus;
      GammaStructure Jminprime = cross.getFFactorseq()->getCC(current, q, pi2, pn2)*polVectorMin;	     
      
      Matrix<1,4> un2_down=Spinor::Bar(Spinor(pn2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass));
      Matrix<1,4> un2_up=Spinor::Bar(Spinor(pn2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass));
      Spinor ui2_down(pi2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass);
      Spinor ui2_up(pi2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass);

      FourVector<double> pi2_cross(Erprimenorm-nu,pperp1*cosphi1+qt*cosqphi,qt*sinqphi,pz2-qvec); //pi2_cross = pr2 - qvec
      FourVector<double> pn2_cross=pi2_cross+q; //pn2=pi2+q (or pr2)
// 	      double t_cross=pow(pn2_cross[0]-Ernorm,2.)-pow(pn2_cross[3]-prz1[it1],2.)-qt*qt;
// 	      complex<double> crossrescatt = rescatter.scatter(t_cross,0);

      GammaStructure J0prime_cross = cross.getFFactorsdiff()->getCC(current, q, pi2_cross,pn2_cross)*polVector0;
      GammaStructure Jplusprime_cross = cross.getFFactorsdiff()->getCC(current, q, pi2_cross,pn2_cross)*polVectorPlus;
      GammaStructure Jminprime_cross = cross.getFFactorsdiff()->getCC(current, q, pi2_cross,pn2_cross)*polVectorMin;	     
      
      Matrix<1,4> un2_down_cross=Spinor::Bar(Spinor(pn2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass));
      Matrix<1,4> un2_up_cross=Spinor::Bar(Spinor(pn2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass));
      Spinor ui2_down_cross(pi2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass);
      Spinor ui2_up_cross(pi2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass);
      
      //summation over all the spin indices
      //check and exploit parity symmetry!!!!
      for(int spinn=-1;spinn<=0;spinn+=2){
	for(int spini_in=-1;spini_in<=1;spini_in+=2){
	  complex<double> currentin0=(spinn==-1?un1_down:un1_up)*J0*(spini_in==-1?ui1_down:ui1_up);
	  complex<double> currentinplus=(spinn==-1?un1_down:un1_up)*Jplus*(spini_in==-1?ui1_down:ui1_up);
	  complex<double> currentinmin=(spinn==-1?un1_down:un1_up)*Jmin*(spini_in==-1?ui1_down:ui1_up);
	  for(int spini_out=-1;spini_out<=1;spini_out+=2){
	    for(int spinr=-1;spinr<=1;spinr+=2){
	      complex<double> currentout0=0.,currentoutplus=0.,currentoutmin=0.;
	      if(!crossed){
		currentout0=conj((spinn==-1?un2_down:un2_up)*J0prime*(spini_out==-1?ui2_down:ui2_up));
		currentoutplus=conj((spinn==-1?un2_down:un2_up)*Jplusprime*(spini_out==-1?ui2_down:ui2_up));
		currentoutmin=conj((spinn==-1?un2_down:un2_up)*Jminprime*(spini_out==-1?ui2_down:ui2_up));
	      }
	      else{
		currentout0=conj((spinr==-1?un2_down_cross:un2_up_cross)*J0prime_cross*(spini_out==-1?ui2_down_cross:ui2_up_cross));
		currentoutplus=conj((spinr==-1?un2_down_cross:un2_up_cross)*Jplusprime_cross*(spini_out==-1?ui2_down_cross:ui2_up_cross));
		currentoutmin=conj((spinr==-1?un2_down_cross:un2_up_cross)*Jminprime_cross*(spini_out==-1?ui2_down_cross:ui2_up_cross));
	      }
	      complex<double> wftemp=0.;
	      for(int M=-2;M<=2;M+=2){
		if(!crossed) wftemp+=cross.getDeutwf()->DeuteronPState(M, spini_in, spinr, nucqcd::Vector3(pperp1*cosphi1,pperp1*sinphi1,pz1))
				*conj(cross.getDeutwf()->DeuteronPState(M, spini_out, spinr, 
					nucqcd::Vector3(pperp1*cosphi1+qt*cosqphi,pperp1*sinphi1+qt*sinqphi,pz2)));
		else wftemp+=cross.getDeutwf()->DeuteronPState(M, spini_in, spinr, nucqcd::Vector3(pperp1*cosphi1,pperp1*sinphi1,pz1))
				*conj(cross.getDeutwf()->DeuteronPState(M, spini_out, spinn, 
					nucqcd::Vector3(-pperp1*cosphi1-qt*cosqphi,-pperp1*sinphi1-qt*sinqphi,-pz2+qvec)));
	      }
	      result+=wftemp*(Q2*Q2/pow(qvec,4.)*currentin0*currentout0+(Q2/(2.*qvec*qvec)+tanhalfth2)
		  *(currentinmin*currentoutmin+currentinplus*currentoutplus))*rescatt;
	      
	    }	    
	  }
	}
      }
      //exploited parity symmetry, hence extra factor 2
      if(!crossed) result*=2./sqrt(Ernorm*Erprimenorm)*nucqcd::mass_d/(2.*(nucqcd::mass_d-Ernorm))/abs(qvec-pz1/Ernorm*(nucqcd::mass_d+nu))
      /abs(qvec-pz2/Erprimenorm*(nucqcd::mass_d+nu));
      else result*=-2.*nucqcd::mass_d/2./sqrt((nucqcd::mass_d-Ernorm)*(nucqcd::mass_d-Erprimenorm))/sqrt(Ernorm*Erprimenorm)
      /abs(qvec-pz1/Ernorm*(nucqcd::mass_d+nu))/abs(qvec-pz2/Erprimenorm*(nucqcd::mass_d+nu));
    }
  }

  
  
  return imag(result);
  

}

void DQEinclusive::calc_CrossincFSI_PVoff2(double &fsi1_off, double &fsi2_off, double Q2,double x, 
				  int current, int integrator, int maxEval){
  
  double nu=Q2/(x*2.*nucqcd::mass_p);
  ffactorseq=new NucleonEMOperator(Q2,proton,ffparam);
  ffactorsdiff=new NucleonEMOperator(Q2,!proton,ffparam);
  //first we perform the two PV integrations, inside we do the other (regular) integrations over the perp coordinates
  //no pt dependence in the pole values for the prz now of course! (neglected).
  
  minpcm=1.E03;
  DQEinclusive::Ftor_PVfirst F;
  F.cross=this;
  F.Q2 = Q2;
  F.x = x;
  F.current = current;
  F.tanhalfth2=electron.GetTan2HalfAngle(Q2,nu);
  F.maxEval=maxEval;
  F.integrator=integrator;
  
  F.f=DQEinclusive::FSI_PV_pz2;
  vector<double>prz1;
  
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  get_prz(prz1,0.,Q2,nu,qvec);
  cout << prz1.size() << " ";
  for(size_t i=0;i<prz1.size();i++) cout << prz1[i] << " ";
  cout << (-nucqcd::mass_d*nucqcd::mass_d+Q2-2.*nucqcd::mass_d*nu+2.*(nucqcd::mass_d+nu)*massr+massi*massi-massr*massr)/2./qvec << endl;

  if(prz1.size()==0){
    cerr<< "implement 0 case"<<endl;
    assert(1==0);
  }
  if(prz1.size()==1)   F.pzpole=prz1[0];
  if(prz1.size()==2) {F.pzpole=prz1[0]<prz1[1]?prz1[0]:prz1[1];}
  if(abs(F.pzpole)>700.){    cerr<< "pole outside boundaries, implement regular integral! "<< F.pzpole << endl;
    assert(1==0);
  }

  F.crossed=0;
  gsl_integration_workspace * w2 
    = gsl_integration_workspace_alloc (1E6);

  double result, error;
  gsl_function F2;
  F2.function = &FSI_PV_pz1;
  F2.params = &F;
  gsl_integration_qawc (&F2, -700., 700.,F.pzpole, 1.e-08, nucqcd::integration_prec, 1E3,
			w2, &result, &error); 
  double sigmamott=nucqcd::alpha_em*nucqcd::alpha_em*(1+electron.GetCosScatterAngle(Q2,nu))/
    (2.*pow(electron.GetBeamEnergy(Q2,nu)*(1-electron.GetCosScatterAngle(Q2,nu)),2.))*nucqcd::hbarc*nucqcd::hbarc*1.E07;
  fsi1_off= 2.*PI/3./nucqcd::mass_d*1.E03/(64.*PI*PI*PI)*result*sigmamott;
  F.crossed=1;
  gsl_integration_qawc (&F2, -700., 700.,F.pzpole, 1.e-08, nucqcd::integration_prec, 1E3,
			w2, &result, &error); 
  fsi2_off= 2.*PI/3./nucqcd::mass_d*1.E03/(64.*PI*PI*PI)*result*sigmamott;

  gsl_integration_workspace_free (w2);
  
  
  //     cout << "fsi " << res << " " << count << endl;

  
  delete ffactorseq;
  delete ffactorsdiff;
  
  return;
}


double DQEinclusive::FSI_PV_pz1(double pz1, void * params){
  Ftor_PVfirst pvint = *(Ftor_PVfirst *) params;
  pvint.var1=pz1;
  double res=0.;
  gsl_integration_workspace * w2 
    = gsl_integration_workspace_alloc (1E6);

  double result, error;
  gsl_function F2;
  F2.function = &Ftor_PVfirst::exec;
  F2.params = &pvint;
  gsl_integration_qawc (&F2, -700., 700.,pvint.pzpole , 1.e-08, nucqcd::integration_prec, 1E3,
			w2, &result, &error); 
  res=result;
  gsl_integration_workspace_free (w2);
  return res;

}

double DQEinclusive::FSI_PV_pz2(double pz1, double pz2, DQEinclusive& cross, 
	      double Q2, double x, double tanhalfth2, int current, bool crossed, int maxEval, int integrator){
  
  numint::array<double,3> lower = {{0.,0.,0.}};
  numint::array<double,3> upper = {{0.7E03,0.7E03,2.*PI}};
  auto integrand = [&](const numint::array<double,3> &xv, numint::vector_d &out) {
    DQEinclusive::FSI_PVfirst_perp(out, pz1, pz2, xv[0], xv[1], xv[2], cross, Q2, x, current, tanhalfth2, crossed);
  };
  auto mdf = numint::make_mdfunction<numint::vector_d,3>(integrand);
  int res=90;
  unsigned ccount=0;
  numint::vector_d ret = numint::vector_d(1,0.);
  switch(integrator){
    case(0):{  //numint adaptive cubature from MIT lib
      res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E01,maxEval,ret,ccount,0);
      break;
    }
    default:{
      cerr << "integrator not supported" << endl;
      assert(1==0);
    }
  }
//   cout << pz1 << " " << pz2 << " " << ret[0] << endl;
//   return ret[0];
}

  
void DQEinclusive::FSI_PVfirst_perp(numint::vector_d & res, double pz1, double pz2, double pperp1, double qt, double qphi, DQEinclusive& cross, 
	    double Q2, double x, int current, double tanhalfth2, bool crossed){
  res= numint::vector_d(1,0.);
  double phi1=0.;
  if(pperp1<1.E-03||qt<1.E-03) { res[0]=0.; return;}
  double cosphi1, sinphi1;
  sincos(phi1,&sinphi1,&cosphi1);
  double cosqphi, sinqphi;
  sincos(qphi,&sinqphi,&cosqphi);
  double qvec=sqrt(Q2+pow(Q2/(2.*cross.getMassi()*x),2.));
  double nu=Q2/(2.*cross.getMassi()*x);
  double s=(nucqcd::mass_d+nu)*(nucqcd::mass_d+nu)-qvec*qvec;
  double pcm=sqrt(s/4.-nucqcd::mass_p*nucqcd::mass_p);
  if(pcm<cross.getMinpcm()) cross.minpcm=pcm;
  double chi=sqrt(s)*pcm*2.;
  FastParticle rescatter(0,0,pcm,0.,0.,Q2,0.,1.,1.,"");

  double pperp2=sqrt(pow(pperp1+qt*cosqphi,2.)+pow(qt*sinqphi,2.));

  complex<double>result=0.;

  double prnorm=sqrt(pperp1*pperp1+pz1*pz1);
  double Ernorm=sqrt(pperp1*pperp1+pz1*pz1+cross.getMassr()*cross.getMassr());
  if(Ernorm<nucqcd::mass_d-200.){
    FourVector<double> q(nu,0.,0.,qvec);
    
    //direct term
    FourVector<double> pi1(nucqcd::mass_d-Ernorm,-pperp1*cosphi1,-pperp1*sinphi1,-pz1); //pi=pD-ps
    FourVector<double> pn1=pi1+q;  //pn1=pi+q
    GammaStructure J0 = cross.getFFactorseq()->getCC(current, q, pi1, pn1)*polVector0;
    GammaStructure Jplus = cross.getFFactorseq()->getCC(current, q, pi1, pn1)*polVectorPlus;
    GammaStructure Jmin = cross.getFFactorseq()->getCC(current, q, pi1, pn1)*polVectorMin;
    
    Matrix<1,4> un1_down=Spinor::Bar(Spinor(pn1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass));
    Matrix<1,4> un1_up=Spinor::Bar(Spinor(pn1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass));
    Spinor ui1_down(pi1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass);
    Spinor ui1_up(pi1,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass);
  
    double Erprimenorm=sqrt(pperp2*pperp2+pz2*pz2+cross.getMassr()*cross.getMassr());
    if(Erprimenorm<nucqcd::mass_d-200.){

      FourVector<double> pi2(nucqcd::mass_d-Erprimenorm,-pperp1*cosphi1-qt*cosqphi,-qt*sinqphi,-pz2); //pi2=pD-ps1+qt
      FourVector<double> pn2=pi2+q; //pn2=pi2+q
      double t=pow(Ernorm-Erprimenorm,2.)-pow(pz1-pz2,2.)-qt*qt;

      complex<double> rescatt = rescatter.scatter(t,0);

      //direct term
      GammaStructure J0prime = cross.getFFactorseq()->getCC(current, q, pi2, pn2)*polVector0;
      GammaStructure Jplusprime = cross.getFFactorseq()->getCC(current, q, pi2, pn2)*polVectorPlus;
      GammaStructure Jminprime = cross.getFFactorseq()->getCC(current, q, pi2, pn2)*polVectorMin;	     
      
      Matrix<1,4> un2_down=Spinor::Bar(Spinor(pn2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass));
      Matrix<1,4> un2_up=Spinor::Bar(Spinor(pn2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass));
      Spinor ui2_down(pi2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass);
      Spinor ui2_up(pi2,cross.getMassi(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass);

      FourVector<double> pi2_cross(Erprimenorm-nu,pperp1*cosphi1+qt*cosqphi,qt*sinqphi,pz2-qvec); //pi2_cross = pr2 - qvec
      FourVector<double> pn2_cross=pi2_cross+q; //pn2=pi2+q
// 	      double t_cross=pow(pn2_cross[0]-Ernorm,2.)-pow(pn2_cross[3]-prz1[it1],2.)-qt*qt;
// 	      complex<double> crossrescatt = rescatter.scatter(t_cross,0);

      GammaStructure J0prime_cross = cross.getFFactorsdiff()->getCC(current, q, pi2_cross,pn2_cross)*polVector0;
      GammaStructure Jplusprime_cross = cross.getFFactorsdiff()->getCC(current, q, pi2_cross,pn2_cross)*polVectorPlus;
      GammaStructure Jminprime_cross = cross.getFFactorsdiff()->getCC(current, q, pi2_cross,pn2_cross)*polVectorMin;	     
      
      Matrix<1,4> un2_down_cross=Spinor::Bar(Spinor(pn2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass));
      Matrix<1,4> un2_up_cross=Spinor::Bar(Spinor(pn2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass));
      Spinor ui2_down_cross(pi2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kDoubleMass);
      Spinor ui2_up_cross(pi2_cross,cross.getMassr(),Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kDoubleMass);
      
      
      //summation over all the spin indices
      //parity symmetry exploited in first summation (checkeD)
      for(int spinn=-1;spinn<=0;spinn+=2){
	for(int spini_in=-1;spini_in<=1;spini_in+=2){
	  complex<double> currentin0=(spinn==-1?un1_down:un1_up)*J0*(spini_in==-1?ui1_down:ui1_up);
	  complex<double> currentinplus=(spinn==-1?un1_down:un1_up)*Jplus*(spini_in==-1?ui1_down:ui1_up);
	  complex<double> currentinmin=(spinn==-1?un1_down:un1_up)*Jmin*(spini_in==-1?ui1_down:ui1_up);
	  for(int spini_out=-1;spini_out<=1;spini_out+=2){
	    for(int spinr=-1;spinr<=1;spinr+=2){
	      complex<double> currentout0=0.,currentoutplus=0.,currentoutmin=0.;
	      if(!crossed){
		currentout0=conj((spinn==-1?un2_down:un2_up)*J0prime*(spini_out==-1?ui2_down:ui2_up));
		currentoutplus=conj((spinn==-1?un2_down:un2_up)*Jplusprime*(spini_out==-1?ui2_down:ui2_up));
		currentoutmin=conj((spinn==-1?un2_down:un2_up)*Jminprime*(spini_out==-1?ui2_down:ui2_up));
	      }
	      else{
		currentout0=conj((spinr==-1?un2_down_cross:un2_up_cross)*J0prime_cross*(spini_out==-1?ui2_down_cross:ui2_up_cross));
		currentoutplus=conj((spinr==-1?un2_down_cross:un2_up_cross)*Jplusprime_cross*(spini_out==-1?ui2_down_cross:ui2_up_cross));
		currentoutmin=conj((spinr==-1?un2_down_cross:un2_up_cross)*Jminprime_cross*(spini_out==-1?ui2_down_cross:ui2_up_cross));
	      }
	      complex<double> wftemp=0.;
	      for(int M=-2;M<=2;M+=2){
		if(!crossed) wftemp+=cross.getDeutwf()->DeuteronPState(M, spini_in, spinr, nucqcd::Vector3(pperp1*cosphi1,pperp1*sinphi1,pz1))
				*conj(cross.getDeutwf()->DeuteronPState(M, spini_out, spinr, 
					nucqcd::Vector3(pperp1*cosphi1+qt*cosqphi,pperp1*sinphi1+qt*sinqphi,pz2)));
		else wftemp+=cross.getDeutwf()->DeuteronPState(M, spini_in, spinr, nucqcd::Vector3(pperp1*cosphi1,pperp1*sinphi1,pz1))
				*conj(cross.getDeutwf()->DeuteronPState(M, spini_out, spinn, 
					nucqcd::Vector3(-pperp1*cosphi1-qt*cosqphi,-pperp1*sinphi1-qt*sinqphi,-pz2+qvec)));
	      }
	      result+=wftemp*(Q2*Q2/pow(qvec,4.)*currentin0*currentout0+(Q2/(2.*qvec*qvec)+tanhalfth2)
		*(currentinmin*currentoutmin+currentinplus*currentoutplus))*rescatt;
	      
	    }	    
	  }
	}
      }
      //extra factor of 2 because of the parity symmetry used.
      if(!crossed) result*=2./sqrt(Ernorm*Erprimenorm)*nucqcd::mass_d/(2.*(nucqcd::mass_d-Ernorm))/abs(qvec-pz1/Ernorm*(nucqcd::mass_d+nu))
      /abs(qvec-pz2/Erprimenorm*(nucqcd::mass_d+nu));
      else result*=-2.*nucqcd::mass_d/2./sqrt((nucqcd::mass_d-Ernorm)*(nucqcd::mass_d-Erprimenorm))/sqrt(Ernorm*Erprimenorm)
      /abs(qvec-pz1/Ernorm*(nucqcd::mass_d+nu))/abs(qvec-pz2/Erprimenorm*(nucqcd::mass_d+nu));
    }
  }

  res[0]=imag(result);
}


bool DQEinclusive::get_prz(vector<double> &sol, double pt, double Q2, double nu, double qvec){
  sol.clear();
  double A=(massi*massi-getMassr()*getMassr()-nucqcd::mass_d*nucqcd::mass_d+Q2-2.*nucqcd::mass_d*nu)/(-2.*(nucqcd::mass_d+nu));
  double B= qvec/(nucqcd::mass_d+nu);
  double aa=B*B-1.;
  double bb=2.*A*B;
  double cc=A*A-getMassr()*getMassr()-pt*pt;
  double discr=bb*bb-4.*aa*cc;
  if(discr<0.) {return 0;}
  if(abs(discr)<1.E-09) {sol.push_back(-bb/(2.*aa)); return 1;}
  if(discr>0.){
    double p1 = (-bb+sqrt(discr))/(2.*aa);
    double Er=sqrt(getMassr()*getMassr()+pt*pt+p1*p1);
    if(SIGN(A+B*p1)==1) sol.push_back(p1);
    double p2 = (-bb-sqrt(discr))/(2.*aa);
    double Er2=sqrt(getMassr()*getMassr()+pt*pt+p2*p2);
    if(SIGN(A+B*p2)==1) sol.push_back(p2);
//      cout << std::setprecision(9)<< sol.size() << " " << A+B*p1 << " " << A+B*p2 << " " << Er << " " << Er2 << " " << p1 << " " << p2 << endl;
    return 1;
  }
}


}  // namespace nucqcd
