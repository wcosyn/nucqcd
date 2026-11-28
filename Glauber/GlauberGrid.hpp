/*! \file GlauberGrid.hpp 
 * \brief Contains declaration of class GlauberGrid
 * \author Wim Cosyn
 * \date 16/08/2011
 * \addtogroup Glauber
 * @{
 */
#ifndef GLAUBERGRID_H
#define GLAUBERGRID_H

#include <cstdarg>

#include <Glauber/AbstractFsiCTGrid.hpp>
#include <Tools/Core/Grid3D.hpp>
#include <vector>
#include <Integrator/numint/numint.hpp>

namespace nucqcd {


/*! \brief A class for a RMSGA ISI/FSI grid, implementing the abstract AbstractFsiCTGrid class
 *
 * Typically an object that is an instance from this class is operated as follows.<BR>
 * 1. Initialize object with constructor GlauberGrid()<BR>
 * 2. Add all particles subject to ISI/FSI with addParticle() <BR>
 * 3. Call fillGrids() or updateGrids() <BR>
 * 4. Add particles that are knocked out from nucleus  (using addKnockout()
)<BR>
 *  5. Interpolate grid for a certain point or print the grid or whatever... 
(use getFsiGridFull_interp3() for instance) <BR>
 * 
 * Every function that takes a \param grid argument: <BR>
 * 0: RMSGA <BR>
 * 1: RMSGA+CT <BR>
 */
class GlauberGrid : public AbstractFsiCTGrid{
public:
  /*! Constructor
   * \param r_grid gridsize in r 
   * \param cth_grid gridsize in costheta
   * \param phi_grid gridsizein phi
   * \param pnucl pointer to an instance of MeanFieldNucleus
   * \param prec precision you want in the integrations
   * \param integrator which integrator: numint::IntegrationMethod::Romberg (numint::cube_romb) or numint::IntegrationMethod::Adaptive (numint::cube_adaptive); the integers 1 and 2 convert with nucqcd::integration_method()
   * \param dir std::string that contains dir with all input, should be the ./share subdir of the project!
   */
  GlauberGrid(const int r_grid, const int cth_grid, const int phi_grid, MeanFieldNucleus *pnucl, 
	      double prec, IntegrationMethod integrator, std::string dir);
  virtual ~GlauberGrid();/*!< Destructor */
  /*!returns the value of the fsi grid for a certain situation at coordinate (r,theta,phi) that has been set previously
   * \param grid 0: RMSGA <BR>
  * 1: RMSGA+CT <BR>
  */
  virtual std::complex<double> getFsiGridN_interp(int grid); 
  /*! the grid numbers of the variants: 0 for GridVariant::Fsi, 1 for GridVariant::Ct, -1 for the others */
  virtual int getGridNumber(GridVariant variant) const;
  
  virtual void printFsi_grid();/*!< Prints the FSI grid for a certain situation*/
  virtual void printFsi_ct_grid(); /*!< Prints the FSI+CT grid for a certain situation */
  /*! Prints a grid grid for a certain situation 
   * \param gridindex 0: RMSGA <BR>
  * 1: RMSGA+CT <BR>
  */  
  virtual void print_grid(int gridindex);

  /*! use the coordinates around the momentum of the particle (FastParticle::getTiltedFrame) for a single particle (default), or the
   * spherical coordinates of the lab for it like for several particles (the code until 2026-11: slow, the cap on the number of
   * evaluations is reached off axis; for comparisons). In the coordinates of the particle the step of the Glauber phase is a limit
   * of the z integral and the profile function a Gaussian in b, as for GlauberThickGridCommon::integrateTilted. */
  void setUseTiltedFrame(bool use) {useTiltedFrame = use;}
  bool getUseTiltedFrame() const {return useTiltedFrame;} /*!< see setUseTiltedFrame */
  unsigned getEvalCount() const {return evalCount;} /*!< number of integrand evaluations of the last tilted integration (diagnostics) */
  
protected:
  std::vector<std::vector<Grid3D<std::complex<double> > > > fsi_grid; /*!< grid that contains the fsi factor, `[shell][m][r][cos theta][phi]` (m: the positive values only, one value for the last shell, that of all the nucleons) */
  std::vector<std::vector<Grid3D<std::complex<double> > > > fsi_ct_grid; /*!< grid that contains the fsi+ct factor, same indices */
    
  
private:
  bool useTiltedFrame = true; /*!< see setUseTiltedFrame */
  unsigned evalCount = 0; /*!< see getEvalCount */
  /*! the integral of the weight (squared radial wave functions times the angular part) over the whole nucleus for a shell and m,
   * which does not depend on the hit point or the particle; computed on first use */
  double wfNorm(int level, int mm);
  std::vector<std::vector<double> > wfnorm; /*!< cache of wfNorm, [shell][m], negative: not computed yet */
  /*! the integrals over the nucleons the particle still has to pass (the ones it has passed for an incoming one) of the weight times
   * the profile function (ret[0]) and the same times the CT factor (ret[1]), in the coordinates around the momentum of the single particle */
  void integrateTilted(int level, int mm, std::vector<double> &ret);
  /*! the FSI factor and the FSI+CT factor (only the latter if onlyCt) of one shell and m for a single particle, from integrateTilted */
  void calcTilted(const int i, const int j, const int k, int level, int mm, bool onlyCt);
  struct Ftor_tilted; /*!< integrator functor of the coordinates around the momentum */
  static void klaas_tilted(numint::vector_d &res, double b, double z, double phi, GlauberGrid &grid, int level, int mm, const double u[3], const double w[3]);


/*! set filenames of the grids, includes "Gl" prefix 
   *\param dir dir where all input/output is located */ 
  virtual void setFilenames(std::string dir);  

  
  virtual void constructAllGrids(); /*!< construct both the fsi and the fsi+ct grids */
  virtual void constructCtGrid();  /*!< construct only the fsi+ct grids */
  /*! calculates the glauberphases for one gridpoint (both FSI and FSI+CT)
   * \param i grid index in r
   * \param j grid index in costheta
   * \param k grid index in phi
   */
  virtual void calcGlauberphasesBoth(const int i, const int j, const int k); 
  /*! calculates the glauberphases for one gridpoint (only FSI+CT)
   * \param i grid index in r
   * \param j grid index in costheta
   * \param k grid index in phi
   */
  virtual void calcGlauberphasesCt(const int i, const int j, const int k);
  virtual void readinFsiGrid(std::ifstream &infile); /*!< read in both the fsi and the fsi+ct grids */
  virtual void readinFsiCtGrid(std::ifstream &infile); /*!< read in only the fsi+ct grids */
  virtual void writeoutFsiGrid(std::ofstream &outfile); /*!< write out both the fsi and the fsi+ct grids */
  virtual void writeoutFsiCtGrid(std::ofstream &outfile); /*!< write out only the fsi+ct grids */
  
  
  /*! struct that is used for integrators */
  struct Ftor_one {

    /*! integrandum function */
    static void exec(const numint::array<double,3> &x, void *param, numint::vector_z &ret) {
      Ftor_one &p = * (Ftor_one *) param;
      p.f(ret,x[0],x[1],x[2],*p.grid,p.level,p.mm);
    }
    GlauberGrid *grid;/*!< pointer to the grid where the integration is performed */
    int level;/*!< knockout level */
    int mm; /*!< index in m_j */
    /*! integrandum 
    * \param res results
    * \param x first integration variable
    * \param y second integration variable
    * \param z third integration variable
    * \param grid the grid instance
    * \param level knockout level
    * \param mm index in m_j
    */
    void (*f)(numint::vector_z & res, double x, double y, double z, GlauberGrid & grid, int level, int mm);
  };
  /*! integrandum function (clean ones)*/
  static void klaas_one_bound(numint::vector_z &, double r, double costheta, double phi, GlauberGrid & grid, int level, int mm);
  /*! integrandum function (clean ones), only CT*/
  static void klaas_one_bound_ct(numint::vector_z &, double r, double costheta, double phi, GlauberGrid & grid, int level, int mm);

};





}  // namespace nucqcd

/** @} */
#endif