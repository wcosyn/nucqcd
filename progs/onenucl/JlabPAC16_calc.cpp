//prog giving transparency estimates for a jlab proposal (CAFE experiment)

#include <Tools/Core/RunLog.hpp>
#include <iostream>
#include <cstdlib>

using namespace std;

#include <Glauber/MeanFieldNucleusThick.hpp>
#include <Glauber/FsiCorrelator.hpp>
#include <Glauber/FastParticle.hpp>
#include <Tools/Core/constants.hpp>
#include <Glauber/GlauberGrid.hpp>
#include <Glauber/OneGlauberGrid.hpp>
#include <Glauber/GlauberGridThick.hpp>
#include <Tools/Kinematics/Kinematics2to2.hpp>
#include <Tools/Kinematics/ElectronKinematics.hpp>
#include <Knockout/EMQECross.hpp>
using namespace nucqcd;

int main(int argc, char *argv[])
{
  nucqcd::RunLog runlog(argc, argv, {"Ebeam", "Q2", "omega", "pm", "cos(phi)", "sharedir", "integrator"});

  double Ebeam=atof(argv[1]);
  double Q2=atof(argv[2]);
  double omega=atof(argv[3]);
  double pm=atof(argv[4]);
  double phi=atof(argv[5]);
  string sharedir=argv[6];
  phi=acos(phi);
  bool screening=0;//atoi(argv[4]);
  double scr=1.;//atof(argv[5]);
  //int nucleus=1;//atoi(argv[6]);
  double prec=1.E-05;//atof(argv[7]);
  IntegrationMethod integrator=(argc>7)? integration_method(std::string(argv[7])) : IntegrationMethod::Adaptive; // optional argv[7]: name or 1-6; divonne is the fastest
  int thick=1;//atoi(argv[9]);
  int maxEval=20000;//atoi(argv[10]);
  
//   string homedir="/home/wim/Code/share";
//   cout << "bla" << endl;
  MeanFieldNucleusThick Fe54(MeanFieldNucleus::Fe54,sharedir);
  MeanFieldNucleusThick Ca40(MeanFieldNucleus::Ca40,sharedir);
  MeanFieldNucleusThick Ca48(MeanFieldNucleus::Ca48,sharedir);

  ElectronKinematics *elec = ElectronKinematics::CreateWithBeamEnergy(Ebeam);
  cout << Ebeam << " " << Q2 << " " << omega << " " << pm << " " << phi << " ";
  vector<EMQECross> obs;
  obs.push_back(EMQECross(*elec,&Fe54,prec,integrator,sharedir,screening,scr));
  obs.push_back(EMQECross(*elec,&Ca40,prec,integrator,sharedir,screening,scr));
  obs.push_back(EMQECross(*elec,&Ca48,prec,integrator,sharedir,screening,scr));
  cout << endl;
  for(unsigned int i=0;i<obs.size();i++){
    double cross=0.;
    double pw=0.;
    for(int plevel=0;plevel<obs[i].getPnucl()->getPLevels();plevel++){
      cout << i << " " << plevel << endl;
      Kinematics2to2 kin(obs[i].getPnucl()->getMassA(),obs[i].getPnucl()->getMassA_min_proton()+(obs[i].getPnucl()->getExcitation())[plevel]
                          ,nucqcd::mass_p,"qsquared:wlab:pklab",Q2,omega,pm);
//       cout << kin.GetPYlab() << " " << acos(kin.GetCosthYlab()) << endl;
      cross+=obs[i].getDiffCross(kin,2,thick,0,0,0,plevel,phi,maxEval,1,0,1.,1.);
      pw+=obs[i].getDiffCross(kin,2,thick,0,0,1,plevel,phi,maxEval,1,0,1.,1.);
    }
    cout << cross << " " << pw << " " << cross/pw << endl;
  }
  cout << endl;

}  