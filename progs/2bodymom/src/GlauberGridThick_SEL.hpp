// Written by Camille Colle. Part of nucqcd, see THIRD_PARTY.md (license) and docs/HISTORY.md.
#ifndef GLAUBERGRIDTHICK_SEL_HPP
#define GLAUBERGRIDTHICK_SEL_HPP

#include <Integrator/numint/numint.hpp>
#include <cmath>
#include <Glauber/FastParticle.hpp>
#include <Glauber/MeanFieldNucleusThick.hpp>
#include <complex>
using std::complex;
#include <iostream>
#include <cassert>
using namespace nucqcd;

/** A class to calculate charge exchange
 *  using the mean field approximation.
 *  Doesn't inherit from the other Glauber
 *  classes. Sorry Wim...
 *
 *  */
class GlauberGridThick_SEL {
	public:
		/** make sure both bpoints and zpoints are always larger than 2 plz **/
		GlauberGridThick_SEL(MeanFieldNucleusThick* nuc,FastParticle& fp,int bpoints, int zpoints);
		~GlauberGridThick_SEL();
		void constructGlauberGrid();
		void printGrid();
		void printDensityGrid();
		void addKnockoutParticle(int level); /**< add a knockout particle, on which no FSIs take place, only to correct for density changes */
		void clearKnockout();
		void calcFSI(double b,double z,complex<double>& res,complex<double>& err);
		complex<double> getFrontFactor();
		complex<double> getInterp(double[]); // remember r,cos\theta and \phi
		complex<double> getInterp(numint::array<double,3>); // remember r,cos\theta and \phi
	private:
		MeanFieldNucleusThick* _nuc; // I use a pointer here because no copy constructor exists yet (needed because dyn. alloc. mem.)
		FastParticle _fp;
		int _bpoints,_zpoints;
		double _bstep,_zstep;
		double _pdens_fctr,_ndens_fctr; // correction for mean density if more than one particle are knocked out
		complex<double>** _grid; /**< data goes here */
		complex<double>** _errorGrid; /**< integrator error estimations go here */
		char _filename[256]; /**< input/output file for the grid */
};


#endif // GLAUBERGRIDTHICK_SEL_HPP
