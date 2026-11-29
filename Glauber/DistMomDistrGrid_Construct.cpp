/*
 * DistMomDistrGrid_Construct.cpp
 * DistMomDistrGrid: computing the distorted momentum distributions
 * (constructAllGrids, constructCtGrid, constructpwGrid and the integrands).
 * Part of the implementation of DistMomDistrGrid, split from DistMomDistrGrid.cpp in 2026-11 (the functions were moved verbatim).
 */

#include <Tools/Core/IntegratorFlag.hpp>
#include <Integrator/numint/cube.hpp>
#include <cstdlib>
#include <Tools/Core/ErrorMessage.hpp>
#include <Tools/Core/ForkPool.hpp>
#include <iostream>
#include <fstream>
#include <gsl/gsl_sf_bessel.h>
#include <cassert>

using namespace std;

#include <Glauber/DistMomDistrGrid.hpp>
#include <Glauber/AbstractFsiCTGrid.hpp>
#include <Tools/Core/constants.hpp>
#include <Tools/Core/Utilfunctions.hpp>
#include <Tools/Core/GridCache.hpp>
#include <Tools/Core/AuxFunction.hpp>
#include <Tools/Core/FourVector.hpp>
#include <Tools/Core/Matrix.hpp>
#include <Tools/Core/Spinor.hpp>
#include <Tools/Core/Rotation.hpp>
#include <Glauber/MeanFieldSpinor.hpp>

namespace nucqcd {


//calc both fsi and fsi+ct grid
void DistMomDistrGrid::constructAllGrids(nucqcd::Rotation & rot){
  constructGrids(rot,false);
}

//calc both fsi and fsi+ct grid
void DistMomDistrGrid::constructpwGrid(){
//   cout << "Constructing pw momentum distribution" << endl;
  //fill the arrays!
  for(int i=0; i<=getPgrid(); i++){
    p_hit = float(i)/getInvPstep();
    // radial integral of r G(r) j_l(p r): a 1D adaptive cubature to 1e-7 relative
    auto radial = [&](const numint::array<double,1> &x, numint::vector_d &out) {
      out = numint::vector_d(1, intRhoRpw(x[0]));  // the integrator hands over an empty vector
    };
    numint::array<double,1> lower = {{0.}};
    numint::array<double,1> upper = {{getPfsigrid()->getPnucleus()->getRange()}};
    numint::vector_d ret(1,0.);
    unsigned count=0;
    numint::cube({numint::IntegrationMethod::Adaptive,1.E-14,1.E-07,100,100000},radial,lower,upper,ret,count,0);
    double result = ret[0];
    rhopwgrid[i] = result*result*2.*getMass()/(sqrt(getMass()*getMass()+p_hit*p_hit)+getMass())*
		    (getPfsigrid()->getPnucleus()->getJ_array()[getShellindex()]+1)/(4.*PI)*(2./PI);  //(2j+1)/(4pi)*(2/pi)
  }
}

//calc only the fsi+ct grid
void DistMomDistrGrid::constructCtGrid(nucqcd::Rotation & rot){
  constructGrids(rot,true);
}

void DistMomDistrGrid::setHitPoint(const int i, const int j, const int k, nucqcd::Rotation & rot){
  p_hit = float(i)/getInvPstep();
  costheta_hit = -2.*j/getCthgrid()+1.;
  sintheta_hit=sqrt(1.-costheta_hit*costheta_hit);
  phi_hit = 2.*PI*k/getPhigrid();
  sincos(phi_hit,&sinphi_hit,&cosphi_hit);
  pvec_hit= nucqcd::Vector3(p_hit*sintheta_hit*cosphi_hit,p_hit*sintheta_hit*sinphi_hit,p_hit*costheta_hit);
  pvec_hit=pvec_hit.Transform(rot);
}

//the momentum distribution at one grid point: the integral over the nucleus, summed over m and the spin of the final nucleon
void DistMomDistrGrid::computePoint(const int i, const int j, const int k, const bool ctOnly){
  const int ngrids=number_of_Grids/2;
  for(int l=0;l<ngrids;l++){
    if(!ctOnly) rhogrid[l][i][j][k]=0.;
    rhoctgrid[l][i][j][k]=0.;
  }
  //symmetry for (-m,-ms)(m,ms), so only half needed, multiply everything by 2 in the end.
  double absprec=1.E-12;
  for(int m=1;m<=getPfsigrid()->getPnucleus()->getJ_array()[shellindex];m+=2){
    getPfsigrid()->clearKnockout();
    getPfsigrid()->addKnockout(getShellindex(),m);
    for(int ms=0;ms<=1;ms++){
      FourVector<double> pf(sqrt(p_hit*p_hit+mass*mass),pvec_hit.X(),pvec_hit.Y(),pvec_hit.Z());
      if(ms) Upm_bar=Spinor::Bar(Spinor(pf,mass,Spinor::Polarization(0.,0.,Spinor::Polarization::kDown),Spinor::kUnity));
      else Upm_bar=Spinor::Bar(Spinor(pf,mass,Spinor::Polarization(0.,0.,Spinor::Polarization::kUp),Spinor::kUnity));
      unsigned count=0;
      numint::array<double,3> lower = {{0.,-1.,0.}};
      numint::array<double,3> upper = {{getPfsigrid()->getPnucleus()->getRange(),1.,2.*PI}};
      auto integrandFn = ctOnly? DistMomDistrGrid::klaas_distint_ct : DistMomDistrGrid::klaas_distint;
      auto integrand = [&](const numint::array<double,3> &x, numint::vector_z &out) { integrandFn(out, x[0], x[1], x[2], *this, m); };
      vector<complex<double> > ret(ctOnly? ngrids : number_of_Grids,0.);
      numint::cube({integrator, absprec, prec, 2000, maxEval}, integrand, lower, upper, ret, count, 0);
      // the absolute precision of the next integrals: a tenth of the requested relative precision of this one (the first FSI grid).
      // (Until 2026-11 this read ret[i], with i the index in p: out of bounds for i >= ret.size(), see the ROADMAP.)
      if(abs(ret[0])*prec*0.1>absprec) absprec=abs(ret[0])*prec*0.1;
      for(int l=0;l<ngrids;l++){
        if(!ctOnly){
          rhogrid[l][i][j][k]+=norm(ret[l]);
          rhoctgrid[l][i][j][k]+=norm(ret[l+ngrids]);
        }
        else rhoctgrid[l][i][j][k]+=norm(ret[l]);
      }
    }
  }
  for(int l=0;l<ngrids;l++){
    //extra factor of 2 due to symmetry
    if(!ctOnly) rhogrid[l][i][j][k]/=pow(2.*PI,3.)/2.;
    rhoctgrid[l][i][j][k]/=pow(2.*PI,3.)/2.;
  }
}

void DistMomDistrGrid::constructGrids(nucqcd::Rotation & rot, const bool ctOnly){
  // One slice of constant p at a time. The points of a slice do not depend on each other and are computed by up to `processes`
  // processes (run_forked); the point at p = 0 and the points along the z axis (cos theta = +-1) are computed for one phi
  // and copied to all of them.
  const int ngrids=number_of_Grids/2;
  const size_t nvalues=size_t(ngrids)*(ctOnly? 1 : 2);
  for(int i=0; i<=getPgrid(); i++){
    std::vector<std::pair<int,int> > tasks;
    if(i==0) tasks.push_back({0,0});
    else for(int j=0;j<=getCthgrid();j++){
      const bool pole=(j==0||j==getCthgrid());
      for(int k=0;k<=getPhigrid();k++){
        tasks.push_back({j,k});
        if(pole) break;
      }
    }
    run_forked(tasks.size(), processes, nvalues,
      [&](size_t t, double *out){
        const int j=tasks[t].first, k=tasks[t].second;
        setHitPoint(i,j,k,rot);
        computePoint(i,j,k,ctOnly);
        for(int l=0;l<ngrids;l++){
          if(!ctOnly) *out++=rhogrid[l][i][j][k];
          *out++=rhoctgrid[l][i][j][k];
        }
      },
      [&](size_t t, const double *in){
        const int j=tasks[t].first, k=tasks[t].second;
        for(int l=0;l<ngrids;l++){
          if(!ctOnly) rhogrid[l][i][j][k]=*in++;
          rhoctgrid[l][i][j][k]=*in++;
        }
      });
    for(const auto &task : tasks){
      const int j=task.first, k=task.second;
      if(i==0){  //p=0 symmetry shortcut
        for(int jj=0;jj<=getCthgrid();jj++) for(int kk=0;kk<=getPhigrid();kk++) for(int l=0;l<ngrids;l++){
          if(!ctOnly) rhogrid[l][i][jj][kk]=rhogrid[l][0][0][0];
          rhoctgrid[l][i][jj][kk]=rhoctgrid[l][0][0][0];
        }
      }
      else if(j==0||j==getCthgrid()){  //theta=0 or Pi symmetry shortcut
        for(int kk=1;kk<=getPhigrid();kk++) for(int l=0;l<ngrids;l++){
          if(!ctOnly) rhogrid[l][i][j][kk]=rhogrid[l][i][j][0];
          rhoctgrid[l][i][j][kk]=rhoctgrid[l][i][j][0];
        }
      }
    }
  }
  // what the loops left in the members: the last point (on the z axis, so phi = 0) and the knockout of its last m
  setHitPoint(getPgrid(),getCthgrid(),0,rot);
  getPfsigrid()->clearKnockout();
  getPfsigrid()->addKnockout(getShellindex(),(getPfsigrid()->getPnucleus()->getJ_array()[shellindex]-1)/2*2+1);
}

// void DistMomDistrGrid::intRhoR(const double r, complex<double> *results, va_list ap){
//   
//   int m = va_arg(ap,int);
//   double *pthetaestimate = va_arg(ap,double*);
//   double *pphiestimate = va_arg(ap,double*);
//   
//   
//   getPfsigrid()->setRinterp(r);
//   rombergerN(this,&DistMomDistrGrid::intRhoCosTheta,-1.,1.,number_of_Grids,
// 	     results,getPrec(),3,6,pthetaestimate, m,  r, pphiestimate);
//   for(int i=0;i<number_of_Grids;i++) results[i]*=r;
//   return;
// }
// 
// void DistMomDistrGrid::intRhoRCT(const double r, complex<double> *results, va_list ap){
//   
//   int m = va_arg(ap,int);
//   double *pthetaestimate = va_arg(ap,double*);
//   double *pphiestimate = va_arg(ap,double*);
// 
//   getPfsigrid()->setRinterp(r);
//   rombergerN(this,&DistMomDistrGrid::intRhoCosThetaCT,-1.,1.,number_of_Grids/2,
// 	     results,getPrec(),3,6,pthetaestimate, m,  r, pphiestimate);
//   for(int i=0;i<number_of_Grids/2;i++) results[i]*=r;
//   return;
// }
// 
double DistMomDistrGrid::intRhoRpw(const double r) const{
  return r*getPfsigrid()->getPnucleus()->getWave_G(getShellindex(),r)
	*gsl_sf_bessel_jl(getPfsigrid()->getPnucleus()->getL_array()[getShellindex()],p_hit*r*nucqcd::inv_hbarc);
}
// void DistMomDistrGrid::intRhoCosTheta(const double costheta, complex<double> *results, va_list ap){
//   
//   int m = va_arg(ap,int);
//   double r = va_arg(ap,double);
//   double *pphiestimate = va_arg(ap,double*);
//   double sintheta=sqrt(1.-costheta*costheta);
//   getPfsigrid()->setCthinterp(costheta);
//   rombergerN(this,&DistMomDistrGrid::intRhoPhi,0.,2.*PI,number_of_Grids,
// 	     results,getPrec(),3,6,pphiestimate, m, r, costheta, sintheta);
//   return;
// }
// 
// void DistMomDistrGrid::intRhoCosThetaCT(const double costheta, complex<double> *results, va_list ap){
//   
//   int m = va_arg(ap,int);
//   double r = va_arg(ap,double);
//   double *pphiestimate = va_arg(ap,double*);
//   double sintheta=sqrt(1.-costheta*costheta);
//   getPfsigrid()->setCthinterp(costheta);
//   rombergerN(this,&DistMomDistrGrid::intRhoPhiCT,0.,2.*PI,number_of_Grids/2,
// 	     results,getPrec(),3,6,pphiestimate, m, r, costheta, sintheta);
//   return;
// }
// 
// 
// void DistMomDistrGrid::intRhoPhi(const double phi, complex<double> *results, va_list ap){
// 
//   int m = va_arg(ap,int);
//   double r = va_arg(ap,double);
//   double costheta = va_arg(ap,double);
//   double sintheta = va_arg(ap,double);
//   double cosphi,sinphi;
//   sincos(phi,&sinphi,&cosphi);
//   
//   MeanFieldSpinor wave(*getPfsigrid()->getPnucleus(),getShellindex(),m,r,costheta,phi);
//   complex<double> exp_pr=exp(-nucqcd::inv_hbarc*pvec_hit*nucqcd::Vector3(r*sintheta*cosphi,r*sintheta*sinphi,r*costheta)*nucqcd::i_unit)
// 			  *(Upm_bar*wave);  
// 
//   for(int i=0;i<number_of_Grids;i++) results[i]=exp_pr*getPfsigrid()->getFsiGridN_interp1(i,phi);
//   return;
// }
// 
// void DistMomDistrGrid::intRhoPhiCT(const double phi, complex<double> *results, va_list ap){
// 
//   int m = va_arg(ap,int);
//   double r = va_arg(ap,double);
//   double costheta = va_arg(ap,double);
//   double sintheta = va_arg(ap,double);
//   double cosphi,sinphi;
//   sincos(phi,&sinphi,&cosphi);
//   MeanFieldSpinor wave(*getPfsigrid()->getPnucleus(),getShellindex(),m,r,costheta,phi);
//   
//   
//   complex<double> exp_pr=exp(-nucqcd::inv_hbarc*pvec_hit*nucqcd::Vector3(r*sintheta*cosphi,r*sintheta*sinphi,r*costheta)*nucqcd::i_unit)
// 			  *(Upm_bar*wave);  
// 
//   for(int i=0;i<number_of_Grids/2;i++) results[i]=exp_pr*getPfsigrid()->getFsiGridN_interp1(i+number_of_Grids/2,phi);
//   return;
// }


void DistMomDistrGrid::klaas_distint(numint::vector_z &results, double r, double costheta, double phi, DistMomDistrGrid & grid, 
			  int m){
  results=numint::vector_z(grid.number_of_Grids,0.);
  double sintheta=sqrt(1.-costheta*costheta);
  double cosphi,sinphi;
  sincos(phi,&sinphi,&cosphi);
  MeanFieldSpinor wave(*grid.getPfsigrid()->getPnucleus(),grid.getShellindex(),m,r,costheta,phi);
  complex<double> exp_pr=exp(-nucqcd::inv_hbarc*((grid.getPvec_hit())*nucqcd::Vector3(r*sintheta*cosphi,r*sintheta*sinphi,r*costheta))*nucqcd::i_unit)
			  *((grid.getUpm_bar())*wave);  
  for(int i=0;i<grid.number_of_Grids;i++) results[i]=exp_pr*grid.getPfsigrid()->getFsiGridN_interp3(i,r,costheta,phi);
  for(int i=0;i<grid.number_of_Grids;i++) results[i]*=r;
  return;
}
/*! integrandum function (clean ones), only CT*/
void DistMomDistrGrid::klaas_distint_ct(numint::vector_z &results, double r, double costheta, double phi, DistMomDistrGrid & grid, 
			      int m){

  results=numint::vector_z(grid.number_of_Grids/2,0.);
  double sintheta=sqrt(1.-costheta*costheta);
  double cosphi,sinphi;
  sincos(phi,&sinphi,&cosphi);
  MeanFieldSpinor wave(*grid.getPfsigrid()->getPnucleus(),grid.getShellindex(),m,r,costheta,phi);
  complex<double> exp_pr=exp(-nucqcd::inv_hbarc*((grid.getPvec_hit())*nucqcd::Vector3(r*sintheta*cosphi,r*sintheta*sinphi,r*costheta))*nucqcd::i_unit)
			  *((grid.getUpm_bar())*wave);  

  for(int i=0;i<grid.number_of_Grids/2;i++) results[i]=exp_pr*
  grid.getPfsigrid()->getFsiGridN_interp3(i+grid.number_of_Grids/2,r,costheta,phi);
  for(int i=0;i<grid.number_of_Grids/2;i++) results[i]*=r;
  return;

}

}  // namespace nucqcd





