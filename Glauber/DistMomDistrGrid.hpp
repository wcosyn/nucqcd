/*! \file DistMomDistrGrid.hpp 
 * \brief Contains declaration of the class DistMomDistrGrid
 * \author Wim Cosyn
 * \date 16/04/2012
 * \addtogroup Glauber
 * @{
 */

#ifndef DISTMOMDISTRGRID_H
#define DISTMOMDISTRGRID_H

#include <string>
#include <complex>
#include <Tools/Core/Vector3.hpp>
#include <Tools/Core/Matrix.hpp>
#include <Tools/Core/ForkPool.hpp>
#include <Tools/Core/Grid3D.hpp>
#include <vector>
#include <Integrator/numint/numint.hpp>
#include <Tools/Core/IntegratorFlag.hpp>

namespace nucqcd {


//forward declaration
class AbstractFsiCTGrid;

/*! \brief A class for a grid of a distorted momentum distribution
 * all momenta in MeV
 * all momentum distributions in fm^3!!!!!!!!!!!!!!!
 */
class DistMomDistrGrid{
public:
  DistMomDistrGrid(); /*!< Default constructor, shouldn't be called, but implemented because of the maps used in RhoTCross */
  /*! Constructor
   * \param shell shell index of the nucleus you want the mom distribution for. 
   * Starts from first proton shell, neutron shells follow
   * \param p_max maximum size of p (in MeV)
   * \param p_grid gridsize in p
   * \param cth_grid gridsize in cos theta
   * \param phi_grid gridsizein phi
   * \param pfsi_grid pointer to a fsi/ct grid
   * \param precision precision you want in the integrations
   * \param integr which integrator: numint::IntegrationMethod::Romberg (numint::cube_romb) or numint::IntegrationMethod::Adaptive (numint::cube_adaptive); the integers 1 and 2 convert with nucqcd::integration_method()
   * \param max_Eval max number of evaluations
   * \param theta_rot [rad] rotation angle that connects momentum frame with glauberframe
   * \param homedir std::string that contains dir with all input, should be the ./share subdir of the project!
   * The grids are cached next to the FSI grids of pfsi_grid (see GridCache.hpp).
   */
  DistMomDistrGrid(const int shell, const double p_max, const int p_grid, const int cth_grid, const int phi_grid,
				   AbstractFsiCTGrid *pfsi_grid, const double precision, const IntegrationMethod integr, 
				   const int max_Eval, const double theta_rot, const std::string homedir);
  // copying, moving and destroying are the defaults: the grids are std::vectors (until 2026-11 they were raw arrays with hand-written copy code)
  
  int getShellindex() const{return shellindex;} /*!< shell level */
  const std::string getRho_Filename() const{return rho_filename;} /*!< returns filename for regular rho grid */
  const std::string getRhoCT_Filename() const{return rhoct_filename;} /*!< returns filename for rho+ct grid */
  const std::string getDir() const{return dir;}/*!< returns the grid cache directory (with trailing /) */ 
  double getMass() const{return mass;} /*!<  mass interacting nucleon*/
  double getPmax() const{return pmax;}/*!<  returns max p size of the grid*/
  int getPgrid() const{return pgrid;}/*!<  returns the gridsize in r*/
  int getCthgrid() const{return cthgrid;}/*!<  returns the gridsize in theta*/
  int getPhigrid() const{return phigrid;}/*!<  returns the gridsize in phi*/
  double getInvPstep() const{return invpstep;}/*!<  returns the inverse of the stepsize of the grid in r*/
  double getInvCthstep() const{return invcthstep;}/*!<  returns the inverse of the stepsize of the grid in theta*/
  double getInvPhistep() const{return invphistep;}/*!<  returns the inverse of the stepsize of the grid in phi*/
  double getS_interp() const{return s_interp;}/*!<  returns s, measure where the point for interpolation is between two indices in r*/
  double getT_interp() const{return t_interp;}/*!<  returns t, measure where the point for interpolation is between two indices in theta*/
  double getU_interp() const{return u_interp;}/*!<  returns u, measure where the point for interpolation is between two indices in phi*/
  double getComp_s_interp() const{return comp_s_interp;}/*!<  returns 1-s*/
  double getComp_t_interp() const{return comp_t_interp;}/*!<  returns 1-t*/
  double getComp_u_interp() const{return comp_u_interp;}/*!<  returns 1-u*/
  int getPindex() const{return pindex;}/*!<  returns the index for r used in the 3d interpolation*/
  int getCthindex() const{return cthindex;}/*!<  returns the index for theta used in the 3d interpolation*/
  int getPhiindex() const{return phiindex;}/*!<  returns the index for phi used in the 3d interpolation */
  AbstractFsiCTGrid * const getPfsigrid() const{return pfsigrid;}/*!<  returns the pointer to the AbstractFsiCTGrid instance */
  
  bool getFilledgrid() const{return filledgrid;} /*!< true when the (FSI) grid is filled */
  bool getFilledctgrid() const{return filledctgrid;} /*!< true when the FSI+CT grid is filled */
  bool getFilledallgrid() const{return filledallgrid;} /*!< true when all grids are filled */
  const nucqcd::Vector3 & getPvec_hit() const{return pvec_hit;} /*!< [MeV] momentum at which the distribution is computed */
  double getP_hit() const{return p_hit;} /*!< [MeV] norm of that momentum */
  double getCostheta_hit() const{return costheta_hit;} /*!< cos(theta) of that momentum */
  double getSintheta_hit() const{return sintheta_hit;} /*!< sin(theta) of that momentum */
  double getPhi_hit() const{return phi_hit;} /*!< [rad] phi of that momentum */
  double getCosphi_hit() const{return cosphi_hit;} /*!< cos(phi) of that momentum */
  double getSinphi_hit() const{return sinphi_hit;} /*!< sin(phi) of that momentum */
  const Matrix<1,4>& getUpm_bar() const{return Upm_bar;} /*!< spinor that gets contracted with the mean-field spinor of the nucleon */
  double getPrec() const{return prec;} /*!< returns the precision in the integrations */
  IntegrationMethod getIntegrator() const{return integrator;} /*!< choice of integrator, see the constructor */
  int getMaxEval() const{return maxEval;} /*!< maximum number of evaluations in the integrations */
  double getThetarot() const{return thetarot;} /*!< [rad] rotation angle between the momentum frame and the Glauber frame */
  const std::vector<double>& getRhopwgrid() const{return rhopwgrid;} /*!< plane-wave momentum distribution grid (depends on |p| only) */
  const std::vector<Grid3D<double> >& getRhogrid() const{return rhogrid;} /*!< distorted momentum distribution grids (without CT), `[grid][p][cos theta][phi]` */
  const std::vector<Grid3D<double> >& getRhoctgrid() const{return rhoctgrid;} /*!< distorted momentum distribution grids with CT, same indices */
  
  void printRho_grid(int gridindex);  /*!< Prints the rho grid for a certain situation*/
  void printRhopw_grid();  /*!< Prints the rho plane wave grid */

  void setPinterp(const double p); /*!< sets the rindex variable used in the 3d interpolation */
  void setCthinterp(const double costheta); /*!< sets the thindex variable used in the 3d interpolation */
  void setPhiinterp(const double phi); /*!< sets the phiindex variable used in the 3d interpolation */
  
  //interpolation functions, one without arguments is a pure virtual function
  /*!returns the value of the momentum distribution for a certain situation at coordinate (p,costheta,phi) */
  double getRhoGridFull_interpvec(int gridindex, const nucqcd::Vector3 &pvec); 
  /*!returns the value of the momentum distribution for a certain situation at coordinate (p,costheta,phi) */
  double getRhoGridFull_interp3(int gridindex, const double p, const double costheta, const double phi); 
  /*!returns the value of the momentum distribution for a certain situation at coordinate (costheta,phi), p has been set previously */
  double getRhoGridFull_interp2(int gridindex, const double costheta, const double phi);
  /*!returns the value of the momentum distribution for a certain situation at coordinate (phi), p&theta have been set previously */
  double getRhoGridFull_interp1(int gridindex, const double phi);
  /*!returns the value of the momentum distribution for a certain situation at coordinate (p,theta,phi) that has been set previously*/
  double getRhoGridFull_interp(int gridindex);
  /*! the number of processes that compute the grid points (default: NUCQCD_CORES from the environment, else 4): the points of a
   * slice of constant p are dealt out to forked worker processes (nucqcd::run_forked); the grid is the same as with one process */
  void setProcesses(int n) {processes = n < 1 ? 1 : n;}
  int getProcesses() const {return processes;} /*!< see setProcesses */
  /*! returns the plane-wave momentum distribution at |p| \param p [MeV] momentum, at most getPmax() */
  double getRhopwGridFull_interp(double p);

   
   /*! fills the momentum distribution grids that are used for interpolation
    * \param rot nucqcd::Rotation if the frame of the missing momentum is different 
    * from the frame that was used to compute the glauberphases
    * 
    */
   void fillGrids(nucqcd::Rotation & rot);  
   /*! updates the momentum distribution grids that are used for interpolation 
    * \param fsigrid pointer to FSI grid you want to make a distorted momentum distribution forw
    * \param level knockout level
    * \param rot nucqcd::Rotation if the frame of the missing momentum is different 
    * from the frame that was used to compute the glauberphases
    * 
    */
   void updateGrids(AbstractFsiCTGrid *fsigrid, int level, nucqcd::Rotation & rot);
  
  
  
private:
  int shellindex; /*!< shell level */
  std::string rho_filename; /*!< filename for regular rho grid */
  std::string rhoct_filename; /*!< filename for rho+ct grid */
  std::string dir;  /*!< grid cache directory (with trailing /) */ 
  double mass; /*!< mass interacting nucleon */ 
  double pmax; /*!< max size of p (MeV) */ 
  int level;  /*!< shell index level */ 
  int pgrid; /*!<  the gridsize in r*/
  int cthgrid; /*!<  the gridsize in theta*/
  int phigrid;/*!<  the gridsize in phi*/
  double invpstep; /*!<  the inverse of the stepsize of the grid in r*/
  double invcthstep;/*!<  the inverse of the stepsize of the grid in theta*/
  double invphistep;/*!<  the inverse of the stepsize of the grid in phi*/
  double s_interp; /*!<  s, measure where the point for interpolation is between two indices in r*/
  double t_interp; /*!<  t, measure where the point for interpolation is between two indices in theta*/
  double u_interp; /*!<  u, measure where the point for interpolation is between two indices in phi*/
  double comp_s_interp; /*!<  1-s*/
  double comp_t_interp; /*!<  1-t*/
  double comp_u_interp; /*!<  1-u*/
  int pindex; /*!<  the index for r used in the 3d interpolation*/
  int cthindex; /*!<  the index for cos(theta) used in the 3d interpolation*/
  int phiindex; /*!<  the index for phi used in the 3d interpolation */
  AbstractFsiCTGrid *pfsigrid;/*!<  the pointer to the fsigrid instance */
  int number_of_Grids; /*!< number of FSI grids of pfsigrid (half of them without CT, half with) */
  int processes = nucqcd::default_processes(); /*!< number of processes that compute the grid points, see setProcesses */
  
  void setFilenames(std::string dir); /*!< set filenames of the grids \param dir dir where all input/output is located */ 

  bool filledgrid; /*!< denotes if the grid has been filled */
  bool filledctgrid; /*!< denotes if the ct grid has been filled */
  bool filledallgrid; /*!< denotes if allthe (possible) grids have been filled */
  nucqcd::Vector3 pvec_hit; /*!< coordinate where the mom distribution is calculated */
  double p_hit;  /*!< p coordinate of the momentum vector point, what the grid depens on */
  double costheta_hit;/*!< cos of theta coordinate of the momentum vector point, what the grid depens on */
  double sintheta_hit;/*!< sin of theta coordinate of the momentum vector point, what the grid depens on */
  double phi_hit;/*!< phi coordinate of the momentum vector point, what the grid depens on */
  double cosphi_hit;/*!< cos of phi coordinate of the momentum vector point, what the grid depens on */
  double sinphi_hit;/*!< sin of phi coordinate of the momentum vector point, what the grid depens on */
  Matrix<1,4> Upm_bar; /*!< holds a spinor that gest contracted with a nucleon MF spinor */
  double prec; /*!< precision in the integrations */
  IntegrationMethod integrator; /*!<choice of integrator */
  int maxEval; /*!< max number of evaluations in the integrations */
  double thetarot; /*!< rotationangle that connects glauberframe with momentumframe*/
        
  std::vector<double> rhopwgrid; /*!< plane-wave momentum distribution grid. only depends on norm of p */
  std::vector<Grid3D<double> > rhogrid; /*!< non-ct momentum distribution grid, `[grid][p][cos theta][phi]` */
  std::vector<Grid3D<double> > rhoctgrid; /*!< ct momentum distribution grid, same indices */
    
  void constructpwGrid(); /*!< construct all grids */
  /*! construct all grids 
    * \param rot nucqcd::Rotation if the frame of the missing momentum is different 
    * from the frame that was used to compute the glauberphases
    */
  void constructAllGrids(nucqcd::Rotation & rot); 
  /*! the loop over the grid points of constructAllGrids and constructCtGrid (slices of constant p, computed by `processes` processes)
    * \param rot see constructAllGrids \param ctOnly only the fsi+ct grids */
  void constructGrids(nucqcd::Rotation & rot, bool ctOnly);
  /*! set the hit point to the grid point i, j, k: p_hit, ..., pvec_hit (rotated with rot) */
  void setHitPoint(int i, int j, int k, nucqcd::Rotation & rot);
  /*! compute the momentum distributions at the grid point i, j, k (the hit point must be set)
    * \param i,j,k grid indices in p, cos theta, phi \param ctOnly only the fsi+ct grids */
  void computePoint(int i, int j, int k, bool ctOnly);
  void readinRhoGrid(std::ifstream &infile); /*!< read in all grids */
  void writeoutRhoGrid(std::ofstream &outfile); /*!< write out all grids */
  /*! construct only the fsi+ct grids
    * \param rot nucqcd::Rotation if the frame of the missing momentum is different 
    * from the frame that was used to compute the glauberphases
    */
  void constructCtGrid(nucqcd::Rotation & rot);  
  void readinRhoCtGrid(std::ifstream &infile); /*!< read in only the fsi+ct grids */
  /*! reads the fsi+ct grid from its cache file, or computes and caches it if the file is missing or incomplete
   * \param rot rotation passed on to constructCtGrid */
  void readinOrConstructCtGrid(nucqcd::Rotation & rot);
  void writeoutRhoCtGrid(std::ofstream &outfile); /*!< write out only the fsi+ct grids */


  /*! function that gets integrated over r, both fsi and fsi+ct grid output
   * \param r [fm] radial coordinate
   * \param results result: contains the glauberphases (fsi and fsi+ct) for a gridpoint
   * \param ap variable parameter list
   */
  void intRhoR(const double r, std::complex<double> *results, va_list ap);
  /*! function that gets integrated over cos(theta), both fsi and fsi+ct grid output
   * \param costheta [] cos of theta coordinate
   * \param results result: contains the glauberphases (fsi and fsi+ct) for a gridpoint
   * \param ap variable parameter list
   */
  void intRhoCosTheta(const double costheta, std::complex<double> *results, va_list ap);
  /*! function that gets integrated over phi, both fsi and fsi+ct grid output
   * \param phi [rad] phi coordinate
   * \param results result: contains the glauberphases (fsi and fsi+ct) for a gridpoint
   * \param ap variable parameter list
   */
  void intRhoPhi(const double phi, std::complex<double> *results, va_list ap);
  /*! function that gets integrated over r, only fsi+ct grid output
   * \param r [fm] radial coordinate
   * \param results result: contains the glauberphases (fsi+ct) for a gridpoint
   * \param ap variable parameter list
   */
  void intRhoRCT(const double r, std::complex<double> *results, va_list ap);
  /*! function that gets integrated over cos(theta), only fsi+ct grid output
   * \param costheta [] cos of theta coordinate
   * \param results result: contains the glauberphases (fsi+ct) for a gridpoint
   * \param ap variable parameter list
   */
  void intRhoCosThetaCT(const double costheta, std::complex<double> *results, va_list ap);
  /*! function that gets integrated over phi, only fsi+ct grid output
   * \param phi [rad] phi coordinate
   * \param results result: contains the glauberphases (fsi+Ct) for a gridpoint
   * \param ap variable parameter list
   */
  void intRhoPhiCT(const double phi, std::complex<double> *results, va_list ap);
  
  /*! integrand of the radial integral of the plane-wave grid: r G(r) j_l(p r) for the shell of the grid, at the momentum p_hit
   * \param r [fm] radial coordinate
   * \return the integrand */
  double intRhoRpw(const double r) const;
  /*! struct for the 1D integrator of the plane-wave grid */
  struct Ftor_pw {
    /*! integrand function */
    static void exec(const numint::array<double,1> &x, void *param, numint::vector_d &ret) {
      Ftor_pw &p = * (Ftor_pw *) param;
      ret = numint::vector_d(1, p.grid->intRhoRpw(x[0]));  // the integrator hands over an empty vector
    }
    DistMomDistrGrid *grid; /*!< the grid whose plane-wave grid is computed */
  };

  /*! struct that is used for integrators (clean ones)*/
  struct Ftor_one {

    /*! integrandum function */
    static void exec(const numint::array<double,3> &x, void *param, numint::vector_z &ret) {
      Ftor_one &p = * (Ftor_one *) param;
      p.f(ret,x[0],x[1],x[2],*p.grid,p.m);
    }
    DistMomDistrGrid *grid;/*!< pointer to the grid where the integration is performed */
    int m;/*!< knockout level */
    /*! integrandum 
    * \param res results
    * \param r first integration variable
    * \param costheta second integration variable
    * \param phi third integration variable
    * \param grid the grid instance
    * \param m index in m_j
     */
    void (*f)(numint::vector_z & res, double r, double costheta, double phi, DistMomDistrGrid & grid, 
	      int m);
  };
  /*! integrandum function (clean ones)*/
  static void klaas_distint(numint::vector_z &, double r, double costheta, double phi, DistMomDistrGrid & grid, 
			    int m);
  /*! integrandum function (clean ones), only CT*/
  static void klaas_distint_ct(numint::vector_z &, double r, double costheta, double phi, DistMomDistrGrid & grid, 
			       int m);
  
  
  
};

}  // namespace nucqcd

/** @} */
#endif