// Written by Camille Colle. Part of nucqcd, see THIRD_PARTY.md (license) and docs/HISTORY.md.
#include <iostream>
using std::cout;
using std::endl;

#include <Glauber/MeanFieldSpinor.hpp>
#include <Tools/Core/Spinor.hpp>
#include <Tools/Core/FourVector.hpp>
#include <Tools/Core/constants.hpp>
#include <Glauber/MeanFieldNucleusThick.hpp>
#include <Glauber/FastParticle.hpp>
#include <Glauber/GlauberGridThick.hpp>

#include <string>
using std::string;
#include <iostream>
using std::cout;
using std::endl;
using std::cerr;
#include <fstream>
using std::ofstream;
#include <Integrator/numint/numint.hpp>
#include <complex>
using std::complex;
#include <iomanip>
using std::setw;
#include <vector>
using std::vector;
using std::pair;
#include <fstream>
using std::ofstream;
#include <cmath>
#include <sstream>
using std::stringstream;
#include <iomanip>
#include <cassert>
using namespace nucqcd;


#define SHAREDIR "/user/home/gent/vsc407/vsc40761/Code/share"
#define FORCE_POS_ENERGY_PROJ 0 // to check WIM's previous results set to True, otherwise set false

void printArray(MeanFieldNucleusThick&, const int*);
void printNucleusInfo(MeanFieldNucleusThick&);
void integrandum(complex<double> &, const numint::array<double,3>&, nucqcd::Vector3&, Spinor*, Spinor*, MeanFieldNucleusThick*, int shellindex1,int m1, int shellindex2, int m2, GlauberGridThick*);


void genPcmList(nucqcd::Vector3 [] , int nsteps); // pass a TVector pointer, will contain list, second argument is number of steps in each perpendicular direction, so length of list is 3*nsteps

double dist2bodymom(MeanFieldNucleusThick&, int,int,nucqcd::Vector3&,nucqcd::Vector3&, nucqcd::Vector3& );
//double dist2bodymom(double,int,int,nucqcd::Vector3& P);

struct F {
	static void exec(const numint::array<double,3> &x, void *param, complex<double> &ret){
		F &p = * (F *) param; // cast void pointer to an struct F pointer
		p.f(ret,x,p.P,p.u_pm,p.u_ps,p.nuc,p.shellindex1,p.m1,p.shellindex2,p.m2,p.grid);
	}
	
	MeanFieldNucleusThick* nuc;
	Spinor *u_pm,*u_ps;
	GlauberGridThick* grid;
	int shellindex1,m1,shellindex2,m2;
	nucqcd::Vector3 P;

	void (*f)(complex<double>& , const numint::array<double,3>&, nucqcd::Vector3& P,Spinor*, Spinor*, MeanFieldNucleusThick*, int, int,int,int,GlauberGridThick*);
};


void note_kinematics(MeanFieldNucleusThick&); // kinematics as in my notes
void symmetric_kinematics(MeanFieldNucleusThick&); 
void symmetric_kinematics(MeanFieldNucleusThick&,int,unsigned); // symmetric kinematics like WIM pg 65


// some util function for my 2bodymomdistributionmatrix
vector< pair<nucqcd::Vector3,double> >** initRho(unsigned n){ // init function -> pass rho as dynamically sized 2D array
       	vector< pair<nucqcd::Vector3,double> > **rho;
	rho = new vector< pair<nucqcd::Vector3,double> >*[n];
	for (unsigned i=0;i<n;i++){ rho[i]=new vector< pair<nucqcd::Vector3,double> >[n]; for (unsigned j=0; j<n; j++) rho[i][j] = vector< pair<nucqcd::Vector3,double> >();}
	return rho;
}	
void delRho(  vector<pair<nucqcd::Vector3,double> >** rho, unsigned n){ // del funtion -> pass rho as dynamically sized 2D array	
	for (unsigned i=0;i<n;i++){ delete[] rho[i];}
	delete[] rho;
}
void writeRho(string filename, MeanFieldNucleusThick& nuc, vector< pair<nucqcd::Vector3,double> >** rho); // write my vector pair matrix shizzle to a file

// util print function

string vecString(nucqcd::Vector3& v)
{
	std::stringstream ss;
	ss << "[" << v.X() << ", " << v.Y() << ", " << v.Z() << "]";
	return ss.str();
}


int main(int argc, char* argv[])
{
	// -- MeanFieldNucleusThick
	MeanFieldNucleusThick nuc = MeanFieldNucleusThick(1,SHAREDIR);
	if (FORCE_POS_ENERGY_PROJ) { cout << "Forcing positive energy contributions in spinors!!!" << endl; }
	if (argc == 3)
	{
		int i=atoi(argv[1]);
		int nsteps = atoi(argv[2]);
		symmetric_kinematics(nuc,i,nsteps);
	} else {
		cerr << " expected 2 input params " << endl;
		exit(1);
		//symmetric_kinematics(nuc);
	}
	return 0;
}

void symmetric_kinematics(MeanFieldNucleusThick& nuc)
{
	unsigned nsteps = 30;
	double PcmRange = 600; // [-...,+...] MeV
	nucqcd::Vector3 Pcm[nsteps];
	for (unsigned i=0; i<nsteps; i++)
	{
		Pcm[i] = nucqcd::Vector3(0.,0.,2.*PcmRange/(nsteps-1)*i-PcmRange); // zrange from -Range to Range
	}
	nucqcd::Vector3 q = nucqcd::Vector3(0.,0.,3000.); // q along z
	vector< pair<nucqcd::Vector3, double> > **rho = initRho(nuc.getPLevels()); //[nuc.getPLevels()][nuc.getPLevels()];
	for (int shellindex1 = 0; shellindex1 < nuc.getPLevels() ; shellindex1++)
	{
		cout << shellindex1+1 << " to " << nuc.getPLevels() << endl;
		for (int shellindex2 = shellindex1; shellindex2 < nuc.getPLevels() ; shellindex2++)
		{
			cout <<">" << shellindex2+1 << " to " << nuc.getPLevels() << endl;
			for (unsigned i=0; i<nsteps;i++)
			{
				double EP = sqrt(4.*nucqcd::mass_p*nucqcd::mass_p+Pcm[i]*Pcm[i]); // energy in COM
				double kz = (Pcm[i].Z()+q.Z())/2.; // because symmetric kinematics: kz is P/2+q, -- Z compos, everything is z --
				double K = sqrt(pow((q.Mag()+EP)/2.,2)-nucqcd::mass_p*nucqcd::mass_p); // kinetic energy of ej nucleons  = (q+P)/2 - rest mass (total com energy at coll = P+q)
				double kperp = sqrt(K*K-kz*kz); // perp component of k of ej nucleons
				double theta = atan2(kperp,kz); // theta of ej nucleons
				nucqcd::Vector3 pf(0.,0.,K), ps(0.,0.,K); // create vectors of ej nucleons
				pf.RotateY(theta); ps.RotateY(-theta); //now rotate them into xz plane
				nucqcd::Vector3 pm = pf-q; // calculate pm
				//nucqcd::Vector3 pm = Pcm[i]-ps;
				cout << i << " to " << nsteps << endl;
				//cout << "P " << vecString(Pcm[i]) << " pm " << vecString(pm) << " ps " << vecString(ps) << endl;	
				double res = dist2bodymom(nuc,shellindex1,shellindex2,Pcm[i],pm,ps);
				rho[shellindex1][shellindex2].push_back(pair<nucqcd::Vector3,double>(Pcm[i],res));
			}
		}
		cout << endl;
	}
	writeRho("rho_glauber_symm_posE.dat",nuc,rho);
	delRho(rho,nuc.getPLevels());
}	




void symmetric_kinematics(MeanFieldNucleusThick& nuc,int i, unsigned nsteps) // for parallel jobs, pass step and total steps
{
	double PcmRange = 600; // [-...,+...] MeV
	nucqcd::Vector3 Pcm = nucqcd::Vector3(0.,0.,2.*PcmRange/(nsteps-1)*i-PcmRange); // zrange from -Range to Range
	nucqcd::Vector3 q = nucqcd::Vector3(0.,0.,3000.); // q along z
	vector< pair<nucqcd::Vector3, double> > **rho = initRho(nuc.getPLevels()); //[nuc.getPLevels()][nuc.getPLevels()];
	for (int shellindex1 = 0; shellindex1 < nuc.getPLevels() ; shellindex1++)
	{
		cout << shellindex1+1 << " to " << nuc.getPLevels() << endl;
		for (int shellindex2 = shellindex1; shellindex2 < nuc.getPLevels() ; shellindex2++)
		{
			cout <<">" << shellindex2+1 << " to " << nuc.getPLevels() << endl;
			double EP = sqrt(4.*nucqcd::mass_p*nucqcd::mass_p+Pcm[i]*Pcm[i]); // energy in COM
			double kz = (Pcm.Z()+q.Z())/2.; // because symmetric kinematics: kz is P/2+q, -- Z compos, everything is z --
			double K = sqrt(pow((q.Mag()+EP)/2.,2)-nucqcd::mass_p*nucqcd::mass_p); // kinetic energy of ej nucleons  = (q+P)/2 - rest mass (total com energy at coll = P+q)
			double kperp = sqrt(K*K-kz*kz); // perp component of k of ej nucleons
			double theta = atan2(kperp,kz); // theta of ej nucleons
			nucqcd::Vector3 pf(0.,0.,K), ps(0.,0.,K); // create vectors of ej nucleons
			pf.RotateY(theta); ps.RotateY(-theta); //now rotate them into xz plane
			nucqcd::Vector3 pm = pf-q; // calculate pm
			//nucqcd::Vector3 pm = Pcm[i]-ps;
			cout << i << " to " << nsteps << endl;
			//cout << "P " << vecString(Pcm[i]) << " pm " << vecString(pm) << " ps " << vecString(ps) << endl;	
			double res = dist2bodymom(nuc,shellindex1,shellindex2,Pcm,pm,ps);
			rho[shellindex1][shellindex2].push_back(pair<nucqcd::Vector3,double>(Pcm,res));
		}
		cout << endl;
	}
	stringstream ss;
	if (FORCE_POS_ENERGY_PROJ){
		ss << "rho_glauber_symm_posE";
	} else {
		ss << "rho_glauber_symm";
	}
	ss << setw(5) << std::setfill('0') << i << ".dat";
	std::setfill(' ');
	writeRho(ss.str(),nuc,rho);
	delRho(rho,nuc.getPLevels());
}	


void note_kinematics(MeanFieldNucleusThick& nuc)
{

	// create Pcm list
	//nucqcd::Vector3 *Pcm = NULL; // explicit NULL initialization, this is good common practise for creating empty pointers!
	int nsteps = 400;
	nucqcd::Vector3 Pcm[3*nsteps];
	genPcmList(Pcm,nsteps);
	// -- Vectors
	nucqcd::Vector3 q = nucqcd::Vector3(0.,0.,1400.); // see distribution of Maarten
	nucqcd::Vector3 pf = 0.8*q;
	pf.RotateY(nucqcd::deg_to_rad*5); // pf now in xz plane
	nucqcd::Vector3 pm = pf-q; // pm also in xz plane
	vector< pair<nucqcd::Vector3, double> >**  rho = NULL; // two shellindices of the nucleons, pair contains P vector and result
	rho = initRho(nuc.getPLevels());
	vector<nucqcd::Vector3> ps_list;	
	
	// make function that constructs whole rho matrix, or list for different quantum number n1,k1,n2,k2
	
	for (int shellindex1 = 0; shellindex1 < nuc.getPLevels() ; shellindex1++)
	{
		cout << shellindex1+1 << " to " << nuc.getPLevels() << endl;
		for (int shellindex2 = shellindex1; shellindex2 < nuc.getPLevels() ; shellindex2++)
		{
			cout <<">" << shellindex2+1 << " to " << nuc.getPLevels() << endl;
	
			for (int i=0; i<3*nsteps; i++)
			{
				cout << ">>" << i+1 << " to " << 3*nsteps << endl;
				nucqcd::Vector3 ps = Pcm[i]-pm;
				double res = dist2bodymom(nuc,shellindex1,shellindex2,Pcm[i],pm,ps);
				rho[shellindex1][shellindex2].push_back(pair<nucqcd::Vector3,double>(Pcm[i],res));
				ps_list.push_back(ps);
			}
		}
	}

	writeRho("rho_glauber_notes.dat",nuc,rho);
	delRho(rho,nuc.getPLevels());
}

void writeRho(string filename, MeanFieldNucleusThick& nuc, vector< pair<nucqcd::Vector3,double> > **rho)
{
	// write to file
	ofstream data(filename.c_str());
	for (int shellindex1=0; shellindex1 < nuc.getPLevels(); shellindex1++)
	{
		for (int shellindex2=shellindex1; shellindex2 < nuc.getPLevels();shellindex2++)
		{
			data << "**n1=" << nuc.getN_array()[shellindex1] << "|k1="<< nuc.getKappas()[shellindex1] << "|l1=" << nuc.getL_array()[shellindex1] << "|j1="<< nuc.getJ_array()[shellindex1];
			data <<  "|n2=" << nuc.getN_array()[shellindex2] << "|k2="<< nuc.getKappas()[shellindex2] << "|l2=" << nuc.getL_array()[shellindex2] << "|j2="<< nuc.getJ_array()[shellindex2] << endl;
			for (vector< pair<nucqcd::Vector3,double> >::iterator it=rho[shellindex1][shellindex2].begin(); it != rho[shellindex1][shellindex2].end(); it++) {
				data << it->first.X() << "\t" << it->first.Y() << "\t" << it->first.Z() << "\t" << it->second << endl;
			}
		}
	}
	data.close();
}
double dist2bodymom(MeanFieldNucleusThick& nuc, int shellindex1, int shellindex2, nucqcd::Vector3& P,nucqcd::Vector3& pm, nucqcd::Vector3& ps)
{

	// GLAUBER stuff -------------------------
	FastParticle proton_pm(0,0,pm,0.,0.,1.,1.,SHAREDIR); // 1: 0=proton, 2: 0=not a beam particle, 3: pm= 3vector of particle, 4: hard scale, 5: decay width, 6 share dir
	FastParticle proton_ps(0,0,ps,0.,0.,1.,1.,SHAREDIR);
	
	GlauberGridThick grid(1,1,1,&nuc,1e-01,IntegrationMethod::Adaptive,SHAREDIR); // 1: 60=rgrid, 2: 20=thetagrid, 3: 10=phigrid, 4: 1e-6= prec, 5: [int]=integrator, 6=share dir
	grid.clearParticles();
	grid.addParticle(proton_pm);
	grid.addParticle(proton_ps);
	cout << "Calculating grids... "; cout.flush();
	grid.updateGrids();
	cout << "  [DONE] " << endl; cout.flush();
	grid.clearKnockout();
	// GLAUBER stuff END ---------------------------
	


	double intgrl_res = 0.; // result of the integral we will return at the end
	nucqcd::Vector3 diff = P-(pm+ps);
	if (diff.Mag() > 1e-12)
	{
		cerr << " com momentum mismatch; difference between P and pm+ps should be zero " << endl;
		cerr << " P  = " << vecString(P) << endl;
		cerr << " pm = " << vecString(pm) << endl;
		cerr << " ps = " << vecString(ps) << endl;
		exit(1);
	}
	// init fourvectors to construct spinors
	FourVector<double> f_pm = FourVector<double>(sqrt(nucqcd::mass_p*nucqcd::mass_p + pm.Dot(pm)) ,pm.X(),pm.Y(),pm.Z());
	FourVector<double> f_ps = FourVector<double>(sqrt(nucqcd::mass_p*nucqcd::mass_p + ps.Dot(ps)), ps.X(), ps.Y(), ps.Z());
	
	if (FORCE_POS_ENERGY_PROJ) // to check Wim's previous results we take a look at pos energy terms (neglect lower part of spinor, so set momentum->zero)
	{
		f_pm = FourVector<double>(sqrt(nucqcd::mass_p*nucqcd::mass_p+pm*pm), 0, 0, 0);
		f_ps = FourVector<double>(sqrt(nucqcd::mass_p*nucqcd::mass_p+ps*ps), 0, 0, 0);
	}

	// prepare integration
	numint::array<double,3> lowerb = {{0.,1.,0.}}; // r, cos(theta), phi
	numint::array<double,3> upperb = {{nuc.getRange(),-1,2.*PI}}; // r, cos(theta), phi
	numint::mdfunction<complex<double>,3> mdf;

	// make struct and set struct parameters
	F f;
	f.nuc = &nuc;
	f.f = integrandum;
	mdf.func = &F::exec;
	mdf.param = &f;
	f.shellindex1 = shellindex1;
	f.shellindex2 = shellindex2;
	f.P = P;
	f.grid = &grid;
	
	Spinor::Polarization::State pol[2] = {Spinor::Polarization::kDown,Spinor::Polarization::kUp}; // make a list to use my beloved basic forloops
	for (int s1=0; s1<2; s1++) // sum s_1
	{
		Spinor u_pm = Spinor(f_pm,nucqcd::mass_p,Spinor::Polarization(0.,0.,pol[s1]),Spinor::kUnity);
		f.u_pm = &u_pm;
		for (int s2=0; s2<2; s2++) // sum s_2
		{
			Spinor u_ps = Spinor(f_ps,nucqcd::mass_p,Spinor::Polarization(0.,0.,pol[s2]),Spinor::kUnity);
			f.u_ps = &u_ps;
			for (int m1 = -nuc.getJ_array()[shellindex1]; m1 <= nuc.getJ_array()[shellindex1]; m1+=2) // sum m1
			{
				// if shellindices are equal, m2 > m1 else we will have double counting!!!
				for (int m2 = (f.shellindex1 == f.shellindex2)? m1+2 : -nuc.getJ_array()[shellindex2] ; m2 <= nuc.getJ_array()[shellindex2]; m2+=2) // Pauli principle -- never forget --
				{
					if ((f.shellindex1==f.shellindex2) && (m1==m2)) m2+=2; // pauli!!!
					if (m2 > nuc.getJ_array()[shellindex2]) break; // we tried to change m2 because pauli but m2 is now 2 large
					//cout << "shellind 1 : " << setw(2) << f.shellindex1 << " shellind2 " << setw(2) <<f.shellindex2 <<" m1 : " << setw(2) << m1 << " , m2 : " << setw(2) << m2 << " pol1 : " << setw(2) << pol[s1] << " pol2: " << setw(2) << pol[s2] << endl;
					grid.clearKnockout();
					grid.addKnockout(shellindex1,m1);
					grid.addKnockout(shellindex2,m2);
					f.m1 = m1;
					f.m2 = m2;
					double prec=1e-08;
					complex<double> ret;
					int maxEval = 10000;
					unsigned count;
					int succes = numint::cube_adaptive(mdf,lowerb,upperb,1e-06,prec,1E02,maxEval,ret,count,0);	
					intgrl_res += norm(ret);
					assert(succes==0);
					//cout << succes << "  --  " << count << " -- " << ret << "    " << intgrl_res << endl;
				} // m2 loop
			} // m1 loop
		} // s2 loop
	} // s1 loop
	return (1./pow(2.*PI,3.))*intgrl_res;
}


void integrandum(complex<double>& res, const numint::array<double,3>& x, nucqcd::Vector3& P, Spinor* u_pm, Spinor* u_ps, MeanFieldNucleusThick* nuc, int shellindex1, int m1, int shellindex2,int m2, GlauberGridThick* grid)
{
	double sinth = sqrt(1.-x[1]*x[1]);
	double PR = P*nucqcd::Vector3(x[0]*sinth*cos(x[2]),x[0]*sinth*sin(x[2]),x[0]*x[1]); // dot product of vector P with vector R
	res = exp(-nucqcd::i_unit*nucqcd::inv_hbarc*PR)*Spinor::Bar(*u_pm)*MeanFieldSpinor(*nuc,shellindex1,m1,x[0],x[1],x[2])*Spinor::Bar(*u_ps)*MeanFieldSpinor(*nuc,shellindex2,m2,x[0],x[1],x[2])*grid->getFsiCtGridFull_interp3(x[0],x[1],x[2]); // Wavefunctions already defined with factor r, so no r^2 that would appear from jacobian, no sin(theta) because we integrate over d(cos(theta))

}



void genPcmList(nucqcd::Vector3 Pcm[], int nsteps) // vary Pcm from -400 to 400 in n steps
{
	// construct a list for Pcm in three perp directions, take x y z, we can rotate later
	// vary Pcm from -400 to 400 [Mev]
	//Pcm = new nucqcd::Vector3[nsteps*3]; // times three because three perp directions
	double normPmin = -800.;
	double normPmax = 800.;
	double Pstep = (normPmax-normPmin)/(nsteps-1); // step value for Pcm
	for (int i=0; i<nsteps;i++) {Pcm[i]=nucqcd::Vector3(normPmin+i*Pstep,0.,0.);} // x-dir
	for (int i=nsteps; i<2*nsteps;i++) Pcm[i]=nucqcd::Vector3(0.,normPmin+(i-nsteps)*Pstep,0); //y-dir
	for (int i=2*nsteps; i<3*nsteps;i++) { Pcm[i]=nucqcd::Vector3(0.,0.,normPmin+(i-2*nsteps)*Pstep);} //z-dir
}










// --------------------- pure info print functions below ---------------------------- //
void printNucleusInfo(MeanFieldNucleusThick& nuc)
{
	cout << "nuc nucleus, with " << nuc.getZ() << " protons and " << nuc.getN() << " neutrons " << endl;
	cout << "Total number of shells " << nuc.getTotalLevels() << " of which " << nuc.getPLevels() << " are proton shells and " << nuc.getNLevels() << " are neutron shells " << endl;
	cout << "n array " << endl; printArray(nuc,nuc.getN_array());
	cout << "k array " << endl; printArray(nuc,nuc.getKappas());
	cout << "l array " << endl; printArray(nuc,nuc.getL_array());
	cout << "j array " << endl; printArray(nuc,nuc.getJ_array()); // returns j_max times two per level!
}

void printArray(MeanFieldNucleusThick &nuc,const int* arr)
{
	cout << " proton shells: " << endl;
	for (int i=0; i<nuc.getPLevels(); i++)
	{
		cout << "   "<< i << ": " << arr[i] << endl;
	}
	cout << " neutron shells: " << endl;
	for (int i=0; i<nuc.getNLevels(); i++)
	{
		cout << "   " << i << ": " << arr[i] << endl;
	}
}
