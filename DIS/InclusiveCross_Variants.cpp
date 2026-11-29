/*
 * InclusiveCross_Variants.cpp
 * InclusiveCross: the Gauss and uniform variants of the FSI cross sections
 * Part of the implementation of the class(es) of InclusiveCross.cpp, split from it in 2026-11 (the functions were moved verbatim).
 */

#include <DIS/InclusiveCross.hpp>
#include <Tools/Core/Utilfunctions.hpp>
#include <Tools/Core/AuxFunction.hpp>
namespace nucqcd {
using namespace std;

void InclusiveCross::calc_F2DincFSI_Gauss(double &fsi1, double &fsi2, double Q2,double x, 
					   std::vector<double> & centrals, std::vector<double> & widths){
  
  fsi1=fsi2=0.;
  std::vector<double> centrals_f=centrals;
  std::vector<double> widths_f=widths;
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,5> &xv, numint::vector_d &out) { InclusiveCross::FSI_int_Gauss(out,xv[0],xv[1],xv[2],xv[3],xv[4],*this,Q2,x,cur_it,cur_it2,centrals_f,widths_f); };
  auto mdf = numint::make_mdfunction<numint::vector_d,5>(integrand);
  numint::vector_d ret(2,0.);
  for(size_t it=0; it<resonances.size(); it++){
    numint::array<double,5> lower = {{centrals[it]-3.*widths[it],0.,-1.,0.,0.}};
    numint::array<double,5> upper = {{centrals[it]+3.*widths[it],1.E03,1.,1.E03,2.*PI}};
    cur_it=it;
    cur_it2=0;
  int res=90;
  unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
    res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E04,1E07,ret,count,0);
  //   cout << res << " " << count << endl;
    fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
    fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
  }
  return;
}

void InclusiveCross::FSI_int_Gauss(numint::vector_d & result, double mass, double prnorm, double costheta, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x, size_t itt, size_t it2,
		      std::vector<double> & centrals, std::vector<double> & widths){

  cross.setResonance(itt,mass);
  FSI_int(result,prnorm,costheta,qt,qphi,cross,Q2,x,0.,itt,it2);  //thetapol is not used by FSI_int (until 2026-11 the call lacked it: see the ROADMAP)
  double coef=exp(-(mass-centrals[itt])*(mass-centrals[itt])/(2.*widths[itt]*widths[itt]))/(widths[itt]*sqrt(2.*PI));
  result[0]*=coef;
  result[1]*=coef;
  return;
}


void InclusiveCross::calc_F2DincFSI_Gauss_off(double &fsi1, double &fsi2, double Q2,double x, 
						std::vector<double> & centrals, std::vector<double> & widths){
  fsi1=fsi2=0.;
  double Wmax=massi;
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  double nu=Q2/(2.*massi*x);
  for(int i=0;i<1000;i++){
    double W=sqrt(-Q2+nucqcd::mass_d*nucqcd::mass_d+2.*nucqcd::mass_d*nu+massr*massr-2.*sqrt(massr*massr+i*i)*(nu+nucqcd::mass_d)+2.*qvec*i);
    if(W>Wmax) Wmax=W;
  }
//   cout << Wmax <<endl;
  
  std::vector<double> centrals_f=centrals;
  std::vector<double> widths_f=widths;
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,5> &xv, numint::vector_d &out) { InclusiveCross::FSI_int_Gauss_off(out,xv[0],xv[1],xv[2],xv[3],xv[4],*this,Q2,x,cur_it,cur_it2,centrals_f,widths_f); };
  auto mdf = numint::make_mdfunction<numint::vector_d,5>(integrand);
  numint::vector_d ret(2,0.);
  for(size_t it=0; it<resonances.size(); it++){
    numint::array<double,5> lower = {{centrals[it]-3.*widths[it],0.,massi,0.,0.}};
    numint::array<double,5> upper = {{centrals[it]+3.*widths[it],1.E03,Wmax,1.E03,2.*PI}};
    cur_it=it;
    /*for(size_t it2=0; it2<resonances.size(); it2++)*/{
      cur_it2=it;
      int res=90;
      unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
      res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E04,1E07,ret,count,0);
    //   cout << res << " " << count << endl;
      fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
      fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
    }
  }
  return;
}


void InclusiveCross::FSI_int_Gauss_off(numint::vector_d & result, double mass, double prt, double W, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x,size_t itt, size_t itt2,
		      std::vector<double> & centrals, std::vector<double> & widths){

  cross.setResonance(itt,mass);
  FSI_int_off(result,prt,W,qt,qphi,cross,Q2,x,0.,itt,itt2);
  double coef=exp(-(mass-centrals[itt])*(mass-centrals[itt])/(2.*widths[itt]*widths[itt]))/(widths[itt]*sqrt(2.*PI));
  result[0]*=coef;
  result[1]*=coef;
  return;
  
}

void InclusiveCross::calc_F2DincFSI_uniform(double &fsi1, double &fsi2, double Q2,double x, 
					    std::vector<double> & centrals, std::vector<double> & widths){
  
  fsi1=fsi2=0.;
  std::vector<double> centrals_f=centrals;
  std::vector<double> widths_f=widths;
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,5> &xv, numint::vector_d &out) { InclusiveCross::FSI_int_uniform(out,xv[0],xv[1],xv[2],xv[3],xv[4],*this,Q2,x,cur_it,cur_it2,centrals_f,widths_f); };
  auto mdf = numint::make_mdfunction<numint::vector_d,5>(integrand);
  numint::vector_d ret(2,0.);
  for(size_t it=0; it<resonances.size(); it++){
    numint::array<double,5> lower = {{centrals[it]-widths[it],0.,-1.,0.,0.}};
    numint::array<double,5> upper = {{centrals[it]+widths[it],1.E03,1.,1.E03,2.*PI}};
    cur_it=it;
    cur_it2=0;
    int res=90;
    unsigned count=0;
    //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
    res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E04,1E07,ret,count,0);
  //   cout << res << " " << count << endl;
    fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
    fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
  }
  return;
}

void InclusiveCross::FSI_int_uniform(numint::vector_d & result, double mass, double prnorm, double costheta, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x, size_t itt, size_t it2,
		      std::vector<double> & centrals, std::vector<double> & widths){

  cross.setResonance(itt,mass);
  FSI_int(result,prnorm,costheta,qt,qphi,cross,Q2,x,0.,itt,it2);  //thetapol is not used by FSI_int (until 2026-11 the call lacked it: see the ROADMAP)
  double coef=1./(2.*widths[itt]);
  result[0]*=coef;
  result[1]*=coef;
  return;
}


void InclusiveCross::calc_F2DincFSI_uniform_off(double &fsi1, double &fsi2, double Q2,double x, 
					      std::vector<double> & centrals, std::vector<double> & widths){
  
  fsi1=fsi2=0.;
  double Wmax=massi;
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  double nu=Q2/(2.*massi*x);
  for(int i=0;i<1000;i++){
    double W=sqrt(-Q2+nucqcd::mass_d*nucqcd::mass_d+2.*nucqcd::mass_d*nu+massr*massr-2.*sqrt(massr*massr+i*i)*(nu+nucqcd::mass_d)+2.*qvec*i);
    if(W>Wmax) Wmax=W;
  }
//   cout << Wmax <<endl;
  
  std::vector<double> centrals_f=centrals;
  std::vector<double> widths_f=widths;
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,5> &xv, numint::vector_d &out) { InclusiveCross::FSI_int_uniform_off(out,xv[0],xv[1],xv[2],xv[3],xv[4],*this,Q2,x,cur_it,cur_it2,centrals_f,widths_f); };
  auto mdf = numint::make_mdfunction<numint::vector_d,5>(integrand);
  numint::vector_d ret(2,0.);
  for(size_t it=0; it<resonances.size(); it++){
    numint::array<double,5> lower = {{centrals[it]-widths[it],0.,massi,0.,0.}};
    numint::array<double,5> upper = {{centrals[it]+widths[it],1.E03,Wmax,1.E03,2.*PI}};
    cur_it=it;
    /*for(size_t it2=0; it2<resonances.size(); it2++)*/{
      cur_it2=it;
      int res=90;
      unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
      res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E04,1E07,ret,count,0);
    //   cout << res << " " << count << endl;
      fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
      fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
    }
  }
  return;
}


void InclusiveCross::FSI_int_uniform_off(numint::vector_d & result, double mass, double prt, double W, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x,size_t itt, size_t itt2,
		      std::vector<double> & centrals, std::vector<double> & widths){

  cross.setResonance(itt,mass);
  FSI_int_off(result,prt,W,qt,qphi,cross,Q2,x,0.,itt,itt2);
  double coef=1./(2.*widths[itt]);
  result[0]*=coef;
  result[1]*=coef;
  return;
  
}

void InclusiveCross::calc_AzzincFSI_uniform(double &azz1, double &azz2, double &fsi1, double &fsi2, double Q2,double x, 
					    std::vector<double> & centrals, std::vector<double> & widths){
  
  azz1=azz2=fsi1=fsi2=0.;
  std::vector<double> centrals_f=centrals;
  std::vector<double> widths_f=widths;
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,5> &xv, numint::vector_d &out) { InclusiveCross::AzzFSI_int_uniform(out,xv[0],xv[1],xv[2],xv[3],xv[4],*this,Q2,x,cur_it,cur_it2,centrals_f,widths_f); };
  auto mdf = numint::make_mdfunction<numint::vector_d,5>(integrand);
  numint::vector_d ret(4,0.);
  for(size_t it=0; it<resonances.size(); it++){
    numint::array<double,5> lower = {{centrals[it]-widths[it],0.,-1.,0.,0.}};
    numint::array<double,5> upper = {{centrals[it]+widths[it],1.E03,1.,1.E03,2.*PI}};
    cur_it=it;
    cur_it2=0;
    int res=90;
    unsigned count=0;
    //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
    res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E04,1E07,ret,count,0);
  //   cout << res << " " << count << endl;
    azz1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
    azz2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
    fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[2];
    fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[3];
  }
  return;
}

void InclusiveCross::AzzFSI_int_uniform(numint::vector_d & result, double mass, double prnorm, double costheta, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x, size_t itt, size_t it2,
		      std::vector<double> & centrals, std::vector<double> & widths){

  cross.setResonance(itt,mass);
  AzzFSI_int(result,prnorm,costheta,qt,qphi,cross,Q2,x,0.,itt,it2);  //as the _off variants: thetapol = 0 (until 2026-11 the call lacked it: a resonance index was used as the angle, see the ROADMAP)
  double coef=1./(2.*widths[itt]);
  result[0]*=coef;
  result[1]*=coef;
  result[2]*=coef;
  result[3]*=coef;
  return;
}


void InclusiveCross::calc_AzzincFSI_uniform_off(double &azz1, double &azz2, double &fsi1, double &fsi2, double Q2,double x, 
					      std::vector<double> & centrals, std::vector<double> & widths){
  
  azz1=azz2=fsi1=fsi2=0.;
  double Wmax=massi;
  double qvec=sqrt(Q2+pow(Q2/(2.*massi*x),2.));
  double nu=Q2/(2.*massi*x);
  for(int i=0;i<1000;i++){
    double W=sqrt(-Q2+nucqcd::mass_d*nucqcd::mass_d+2.*nucqcd::mass_d*nu+massr*massr-2.*sqrt(massr*massr+i*i)*(nu+nucqcd::mass_d)+2.*qvec*i);
    if(W>Wmax) Wmax=W;
  }
//   cout << Wmax <<endl;
  
  std::vector<double> centrals_f=centrals;
  std::vector<double> widths_f=widths;
  size_t cur_it=0, cur_it2=0; //current resonance iterators, set in the loop below
  auto integrand = [&](const numint::array<double,5> &xv, numint::vector_d &out) { InclusiveCross::AzzFSI_int_uniform_off(out,xv[0],xv[1],xv[2],xv[3],xv[4],*this,Q2,x,cur_it,cur_it2,centrals_f,widths_f); };
  auto mdf = numint::make_mdfunction<numint::vector_d,5>(integrand);
  numint::vector_d ret(4,0.);
  for(size_t it=0; it<resonances.size(); it++){
    numint::array<double,5> lower = {{centrals[it]-widths[it],0.,massi,0.,0.}};
    numint::array<double,5> upper = {{centrals[it]+widths[it],1.E03,Wmax,1.E03,2.*PI}};
    cur_it=it;
    /*for(size_t it2=0; it2<resonances.size(); it2++)*/{
      cur_it2=it;
      int res=90;
      unsigned count=0;
  //     res = numint::cube_romb(mdf,lower,upper,1.E-08,nucqcd::integration_prec,ret,count,0);
      res = numint::cube_adaptive(mdf,lower,upper,1.E-08,nucqcd::integration_prec,1E04,1E07,ret,count,0);
    //   cout << res << " " << count << endl;
      azz1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[0];
      azz2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[1];
      fsi1+= 2.*PI*2.*massi/nucqcd::mass_d*ret[2];
      fsi2+= 2.*PI*2.*massi/nucqcd::mass_d*ret[3];
    }
  }
  return;
}


void InclusiveCross::AzzFSI_int_uniform_off(numint::vector_d & result, double mass, double prt, double W, double qt, 
		      double qphi, InclusiveCross& cross, double Q2, double x,size_t itt, size_t itt2,
		      std::vector<double> & centrals, std::vector<double> & widths){

  cross.setResonance(itt,mass);
  AzzFSI_int_off(result,prt,W,qt,qphi,cross,Q2,x,0.,itt,itt2);
  double coef=1./(2.*widths[itt]);
  result[0]*=coef;
  result[1]*=coef;
  result[2]*=coef;
  result[3]*=coef;
  return;
  
}




}  // namespace nucqcd
