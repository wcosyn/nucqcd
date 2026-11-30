/*! \file AbstractFsiCTGrid.hpp 
 * \brief Contains declaration of abstract class AbstractFsiCTGrid
 * \author Wim Cosyn
 * \date 18/08/2011
 * \addtogroup Glauber
 * @{
 */

#ifndef ABSTRACTFSICTGRID_H
#define ABSTRACTFSICTGRID_H

#include <string>
#include <complex>
#include <vector>

#include <Glauber/MeanFieldNucleus.hpp>
#include <Glauber/AbstractFsiGrid.hpp>

namespace nucqcd {


/*! \brief An abstract class for a ISI/FSI with also a grid for CT ISI/FSI
 * 
 * Typically an object that is inherited from this class is operated as follows.<BR>
 * 1. Initialize object with constructor AbstractFsiCTGrid()<BR>
 * 2. Add all particles subject to ISI/FSI with addParticle() <BR>
 * 3. Call fillGrids() or updateGrids() <BR>
 * 4. Add particles that are knocked out from nucleus  (using addKnockout()
)<BR>
 *  5. Interpolate grid for a certain point or print the grid or whatever... 
(use getFsiGridFull_interp3() for instance) <BR>
 * 
 */
class AbstractFsiCTGrid : public AbstractFsiGrid{
public:
  /*! Constructor
   * \param r_grid gridsize in r 
   * \param cth_grid gridsize in costheta
   * \param phi_grid gridsizein phi
   * \param pnucl pointer to an instance of MeanFieldNucleus
   * \param prec you want in the integration (for heavy nuclei see "Precision and heavy nuclei" in the description of AbstractFsiGrid)
   * \param integrator which integrator: numint::IntegrationMethod::Romberg (numint::cube_romb) or numint::IntegrationMethod::Adaptive (numint::cube_adaptive); ; Adaptive is the best choice for the Glauber grids (the Cuba methods work but are slower there, Divonne by 10x along z at 1e-3, see docs/integrator_benchmark.md, Part D); integers and names convert with nucqcd::integration_method()
   * \param dir std::string that contains dir with all input, should be the ./share subdir of the project!
   */
  AbstractFsiCTGrid(const int r_grid, const int cth_grid, const int phi_grid, MeanFieldNucleus *pnucl, 
		    double prec, IntegrationMethod integrator, std::string dir);
  virtual ~AbstractFsiCTGrid(); /*!< Destructor */

  const std::string getFsi_Ct_Filename() const;/*!< returns filename for regular fsi+ct grid */

  virtual void fillGrids();  /*!< fills the fsi grids that are used for interpolation */
  virtual void updateGrids();  /*!< updates the fsi grids that are used for interpolation */

protected:
  virtual void setFilenames(std::string dir); /*!< set filenames of the grids \param dir grid cache directory, plus the file name prefixes of the derived classes */ 
  bool filledctgrid; /*!< denotes if the ct grid has been filled */
  std::string fsi_ct_filename; /*!< filename for fsi+ct grid */

  
private:

  void readinOrConstructCtGrid(); /*!< reads the fsi+ct grid from its cache file, or computes and caches it if the file is missing or incomplete */
  virtual void constructCtGrid()=0;  /*!< construct only the fsi+ct grids, pure virtual! */
  virtual void readinFsiCtGrid(std::ifstream &infile)=0; /*!< read in only the fsi+ct grids, pure virtual! */
  virtual void writeoutFsiCtGrid(std::ofstream &outfile)=0; /*!< write out only the fsi+ct grids, pure virtual! */
};

}  // namespace nucqcd

/** @} */
#endif
