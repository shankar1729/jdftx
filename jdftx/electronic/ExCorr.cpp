/*-------------------------------------------------------------------
Copyright 2012 Ravishankar Sundararaman

This file is part of JDFTx.

JDFTx is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

JDFTx is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with JDFTx.  If not, see <http://www.gnu.org/licenses/>.
-------------------------------------------------------------------*/

#include <electronic/ExCorr.h>
#include <electronic/Basis.h>
#include <electronic/Everything.h>
#include <electronic/ExactExchange.h>
#include <electronic/ExCorr_internal.h>
#include <electronic/ExCorr_internal_LDA.h>
#include <electronic/ExCorr_internal_GGA.h>
#include <electronic/ExCorr_internal_mGGA.h>
#include <electronic/ExCorr_OrbitalDep_GLLBsc.h>
#include <core/Thread.h>
#include <core/Units.h>
#include <core/GpuUtil.h>
#include <core/VectorField.h>
#include <perturb/PerturbationSolver.h>

//---------------- Subset wrapper for MPI parallelization --------------------

void Functional::evaluateSub(int iStart, int iStop,
	std::vector<const double*> n, std::vector<const double*> sigma,
	std::vector<const double*> lap, std::vector<const double*> tau,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma,
	std::vector<double*> E_lap, std::vector<double*> E_tau) const
{
	struct Offset
	{	int iStart;
		std::vector<const double*> operator()(std::vector<const double*> v) { auto vOut=v; for(auto& p: vOut) if(p) p+=iStart; return vOut; }
		std::vector<double*> operator()(std::vector<double*> v) { auto vOut=v; for(auto& p: vOut) if(p) p+=iStart; return vOut; }
	}
	offset;
	offset.iStart = iStart;
	evaluate(iStop-iStart, offset(n), offset(sigma), offset(lap), offset(tau), E ? E+iStart : 0, offset(E_n), offset(E_sigma), offset(E_lap), offset(E_tau));
}

//---------------- Spin-density-matrix transformations for noncollinear magentism --------------------

void spinDiagonalize(int N, std::vector<const double*> n, std::vector<const double*> x, std::vector<double*> xDiag)
{	threadedLoop(spinDiagonalize_calc, N, n, x, xDiag);
}
void spinDiagonalizeGrad(int N, std::vector<const double*> n, std::vector<const double*> x, std::vector<const double*> E_xDiag, std::vector<double*> E_n, std::vector<double*> E_x)
{	threadedLoop(spinDiagonalizeGrad_calc, N, n, x, E_xDiag, E_n, E_x);
}
#ifdef GPU_ENABLED
void spinDiagonalize_gpu(int N, std::vector<const double*> n, std::vector<const double*> x, std::vector<double*> xDiag);
void spinDiagonalizeGrad_gpu(int N, std::vector<const double*> n, std::vector<const double*> x, std::vector<const double*> E_xDiag, std::vector<double*> E_n, std::vector<double*> E_x);
#endif

//---------------- LDA thread launcher / gpu switch --------------------

FunctionalLDA::FunctionalLDA(LDA_Variant variant, double scaleFac) : Functional(scaleFac), variant(variant)
{	switch(variant)
	{	case LDA_X_Slater:  logPrintf("Initalized Slater LDA exchange.\n"); break;
		case LDA_C_PZ:      logPrintf("Initalized Perdew-Zunger LDA correlation.\n"); break;
		case LDA_C_PW:      logPrintf("Initalized Perdew-Wang LDA correlation.\n"); break;
		case LDA_C_PW_prec: logPrintf("Initalized Perdew-Wang LDA correlation (extended precision).\n"); break;
		case LDA_C_VWN:     logPrintf("Initalized Vosko-Wilk-Nusair LDA correlation.\n"); break;
		case LDA_XC_Teter:  logPrintf("Initalized Teter93 LSD exchange+correlation.\n"); break;
		case LDA_KE_TF:     logPrintf("Initalized Thomas-Fermi LDA kinetic energy.\n"); break;
	}
}

template<LDA_Variant variant, int nCount>
void LDA(int N, array<const double*,nCount> n, double* E, array<double*,nCount> E_n, double scaleFac)
{	threadedLoop(LDA_calc<variant,nCount>::compute, N, n, E, E_n, scaleFac);
}
void LDA(LDA_Variant variant, int N, std::vector<const double*> n, double* E, std::vector<double*> E_n, double scaleFac)
{	SwitchTemplate_spin(SwitchTemplate_LDA, variant, n.size(), LDA, (N, n, E, E_n, scaleFac) )
}
#ifdef GPU_ENABLED
void LDA_gpu(LDA_Variant variant, int N, std::vector<const double*> n, double* E, std::vector<double*> E_n, double scaleFac);
#endif

void FunctionalLDA::evaluate(int N, std::vector<const double*> n, std::vector<const double*> sigma,
	std::vector<const double*> lap, std::vector<const double*> tau,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma,
	std::vector<double*> E_lap, std::vector<double*> E_tau) const
{	//LDA: so ignore sigma, lap, tau and call the above functions (CPU/GPU as appropriate)
	assert(n.size()==1 || n.size()==2);
	callPref(LDA)(variant, N, n, E, E_n, scaleFac);
}

//---------------- GGA thread launcher / gpu switch --------------------

FunctionalGGA::FunctionalGGA(GGA_Variant variant, double scaleFac, double param)
: Functional(scaleFac), variant(variant), param(param)
{	switch(variant)
	{	case GGA_X_PBE: logPrintf("Initalized PBE GGA exchange.\n"); break;
		case GGA_C_PBE: logPrintf("Initalized PBE GGA correlation.\n"); break;
		case GGA_X_PBEsol: logPrintf("Initalized PBEsol GGA exchange.\n"); break;
		case GGA_C_PBEsol: logPrintf("Initalized PBEsol GGA correlation.\n"); break;
		case GGA_X_PW91: logPrintf("Initalized PW91 GGA exchange.\n"); break;
		case GGA_C_PW91: logPrintf("Initalized PW91 GGA correlation.\n"); break;
		case GGA_X_wPBE_SR: logPrintf("Initialized omega-PBE short-ranged GGA exchange with omega = %lg.\n", param); break;
		case GGA_X_GLLBsc: logPrintf("Initalized GLLB-sc GGA exchange potential.\n"); break;
		case GGA_X_LB94: logPrintf("Initalized LB94 GGA exchange potential correction.\n"); break;
		case GGA_KE_VW: logPrintf("Initialized von Weisacker kinetic energy gradient correction.\n"); break; 
		case GGA_KE_PW91: logPrintf("Initialized PW91 GGA kinetic energy.\n"); break; 
	}
}

template<GGA_Variant variant, bool spinScaling, int nCount>
void GGA(int N, array<const double*,nCount> n, array<const double*,2*nCount-1> sigma,
	double* E, array<double*,nCount> E_n, array<double*,2*nCount-1> E_sigma, double scaleFac, double param)
{	threadedLoop(GGA_calc<variant,spinScaling,nCount>::compute, N, n, sigma, E, E_n, E_sigma, scaleFac, param);
}
void GGA(GGA_Variant variant, int N, std::vector<const double*> n, std::vector<const double*> sigma,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma, double scaleFac, double param)
{	SwitchTemplate_spin(SwitchTemplate_GGA, variant, n.size(), GGA, (N, n, sigma, E, E_n, E_sigma, scaleFac, param) )
}
#ifdef GPU_ENABLED
void GGA_gpu(GGA_Variant variant, int N, std::vector<const double*> n, std::vector<const double*> sigma,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma, double scaleFac, double param);
#endif

void FunctionalGGA::evaluate(int N, std::vector<const double*> n, std::vector<const double*> sigma,
	std::vector<const double*> lap, std::vector<const double*> tau,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma,
	std::vector<double*> E_lap, std::vector<double*> E_tau) const
{	//GGA: so ignore lap, tau and call the above functions (CPU/GPU as appropriate)
	assert(n.size()==1 || n.size()==2);
	callPref(GGA)(variant, N, n, sigma, E, E_n, E_sigma, scaleFac, param);
}


//---------------- metaGGA thread launcher / gpu switch --------------------

FunctionalMGGA::FunctionalMGGA(mGGA_Variant variant, double scaleFac) : Functional(scaleFac), variant(variant)
{	switch(variant)
	{	case mGGA_X_TPSS: logPrintf("Initalized TPSS mGGA exchange.\n"); break;
		case mGGA_C_TPSS: logPrintf("Initalized TPSS mGGA correlation.\n"); break;
		case mGGA_X_revTPSS: logPrintf("Initalized revTPSS mGGA exchange.\n"); break;
		case mGGA_C_revTPSS: logPrintf("Initalized revTPSS mGGA correlation.\n"); break;
	}
}

template<mGGA_Variant variant, bool spinScaling, int nCount>
void mGGA(int N, array<const double*,nCount> n, array<const double*,2*nCount-1> sigma,
	array<const double*,nCount> lap, array<const double*,nCount> tau,
	double* E, array<double*,nCount> E_n, array<double*,2*nCount-1> E_sigma,
	array<double*,nCount> E_lap, array<double*,nCount> E_tau, double scaleFac)
{	threadedLoop(mGGA_calc<variant,spinScaling,nCount>::compute, N,
		n, sigma, lap, tau, E, E_n, E_sigma, E_lap, E_tau, scaleFac);
}
void mGGA(mGGA_Variant variant, int N, std::vector<const double*> n, std::vector<const double*> sigma,
	std::vector<const double*> lap, std::vector<const double*> tau,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma,
	std::vector<double*> E_lap, std::vector<double*> E_tau, double scaleFac)
{	SwitchTemplate_spin(SwitchTemplate_mGGA, variant, n.size(), mGGA, (N,
		n, sigma, lap, tau, E, E_n, E_sigma, E_lap, E_tau, scaleFac) )
}
#ifdef GPU_ENABLED
void mGGA_gpu(mGGA_Variant variant, int N, std::vector<const double*> n, std::vector<const double*> sigma,
	std::vector<const double*> lap, std::vector<const double*> tau,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma,
	std::vector<double*> E_lap, std::vector<double*> E_tau, double scaleFac);
#endif

void FunctionalMGGA::evaluate(int N, std::vector<const double*> n, std::vector<const double*> sigma,
	std::vector<const double*> lap, std::vector<const double*> tau,
	double* E, std::vector<double*> E_n, std::vector<double*> E_sigma,
	std::vector<double*> E_lap, std::vector<double*> E_tau) const
{	//mGGA: so ignore lap, tau and call the above functions (CPU/GPU as appropriate)
	assert(n.size()==1 || n.size()==2);
	callPref(mGGA)(variant, N, n, sigma, lap, tau, E, E_n, E_sigma, E_lap, E_tau, scaleFac);
}



//---------------------------- LibXC wrapper -----------------------------
#ifdef LIBXC_ENABLED
#include <xc.h>

#if defined(GPU_ENABLED) && defined(LIBXC_CUDA)
	#define callXC(functionName) functionName##_gpu
	#define dataXC dataGpu
	bool onGpuXC = true;
#else
	#define callXC(functionName) functionName
	#define dataXC data
	bool onGpuXC = false;
#endif

template<typename T> void init_zero(ManagedArray<T>& arr, int N)
{	arr.init(N, onGpuXC);
	callXC(eblas_zero)(N, arr.dataXC());
}

#if XC_MAJOR_VERSION >= 4
//Provide wrapper emulating libxc v3's interface to get XC reference:
char const* xc_func_info_get_ref(const xc_func_info_type *info, int number)
{	return xc_func_info_get_references(info, number)->ref;
}
#endif

//! LibXC wrapper that provides an interface similar to that of the internal functionals
//! with minor differences to handle the different data order and conventions used by LibXC
class FunctionalLibXC
{	xc_func_type funcUnpolarized, funcPolarized;
public:
	bool needsSigma() const { return funcUnpolarized.info->family != XC_FAMILY_LDA; } //!< gradients needed for GGA and HYB_GGA
	bool isMGGA() const { return funcUnpolarized.info->family == XC_FAMILY_MGGA || funcUnpolarized.info->family == XC_FAMILY_HYB_MGGA; }
	bool needsLap() const { return isMGGA(); } //!< MGGAs may need laplacian
	bool needsTau() const { return isMGGA(); } //!< MGGAs need KE density
	bool hasExchange() const { return funcUnpolarized.info->kind == XC_EXCHANGE || funcUnpolarized.info->kind == XC_EXCHANGE_CORRELATION; }
	bool hasCorrelation() const { return funcUnpolarized.info->kind == XC_CORRELATION || funcUnpolarized.info->kind == XC_EXCHANGE_CORRELATION; }
	bool hasKinetic() const { return funcUnpolarized.info->kind == XC_KINETIC; }
	bool hasEnergy() const { return (funcUnpolarized.info->flags & XC_FLAGS_HAVE_EXC); }
	double exxScale() const { return funcUnpolarized.cam_omega>0 ? funcUnpolarized.cam_beta : funcUnpolarized.cam_alpha; }
	double exxOmega() const { return funcUnpolarized.cam_omega; }
	
	FunctionalLibXC(int xcCode, const char* typeName)
	{	if(xc_func_init(&funcUnpolarized, xcCode, XC_UNPOLARIZED) != 0)
			die("Error initializing LibXC unpolarized %s functional\n", typeName);
		if(xc_func_init(&funcPolarized, xcCode, XC_POLARIZED) != 0)
			die("Error initializing LibXC polarized %s functional\n", typeName);
		//LibXC convention: cam_alpha x full-range + cam_beta x erfc-screened exact exchange; only one of these can be included
		if(funcUnpolarized.cam_omega && funcUnpolarized.cam_alpha)
			die("LibXC functional '%s' needs both full-range (%lg) and screened (%lg) exact exchange, which is not supported.\n",
				funcUnpolarized.info->name, funcUnpolarized.cam_alpha, funcUnpolarized.cam_beta);
		
		logPrintf("Initialized LibXC %s functional '%s'\n", typeName, funcUnpolarized.info->name);
		
		Citations::add("LibXC library of exchange-correlation functions",
			"M. A. L. Marques, M. J. T. Oliveira and T. Burnus, Comput. Phys. Commun. 183, 2272 (2012)");
		Citations::add(
			funcUnpolarized.info->name + string(" ") + typeName + string(" functional"),
				xc_func_info_get_ref(funcUnpolarized.info,0) );
	}
	~FunctionalLibXC()
	{	xc_func_end(&funcUnpolarized);
		xc_func_end(&funcPolarized);
	}
	
	//! Like Functional::evaluate, except different spin components are stored together
	//! and the computed energy is per-particle (e) instead of per volume (E).
	void evaluate(int nCount, int N,
		const double* n, const double* sigma, const double* lap, const double* tau,
		double* e, double* E_n, double* E_sigma, double* E_lap, double* E_tau) const
	{
		assert(nCount==1 || nCount==2);
		const xc_func_type& func = (nCount==1) ? funcUnpolarized : funcPolarized;
		int sigmaCount = 2*nCount-1; //1 for unpolarized, 3 for polarized
		int Nn = N * nCount;
		int Nsigma = N * sigmaCount;
		//Allocate temporaries:
		ManagedArray<double> eTemp, E_nTemp, E_sigmaTemp, E_lapTemp, E_tauTemp; 
		init_zero(eTemp, N);
		if(E_n)
		{	init_zero(E_nTemp, Nn);
			if(needsSigma()) init_zero(E_sigmaTemp, Nsigma);
			if(needsLap()) init_zero(E_lapTemp, Nn);
			if(needsTau()) init_zero(E_tauTemp, Nn);
		}
		//Invoke appropriate LibXC function in scratch space:
		if(needsTau())
		{	if(E_n) //need gradient
			{	if(hasEnergy())
					xc_mgga_exc_vxc(&func, N, n, sigma, lap, tau,
						eTemp.dataXC(), E_nTemp.dataXC(), E_sigmaTemp.dataXC(), E_lapTemp.dataXC(), E_tauTemp.dataXC());
				else
					xc_mgga_vxc(&func, N, n, sigma, lap, tau, E_nTemp.dataXC(), E_sigmaTemp.dataXC(), E_lapTemp.dataXC(), E_tauTemp.dataXC());
			}
			else if(hasEnergy()) xc_mgga_exc(&func, N, n, sigma, lap, tau, eTemp.dataXC());
		}
		else if(needsSigma())
		{	if(E_n) //need gradient
			{	if(hasEnergy()) xc_gga_exc_vxc(&func, N, n, sigma, eTemp.dataXC(), E_nTemp.dataXC(), E_sigmaTemp.dataXC());
				else xc_gga_vxc(&func, N, n, sigma, E_nTemp.dataXC(), E_sigmaTemp.dataXC());
			}
			else if(hasEnergy()) xc_gga_exc(&func, N, n, sigma, eTemp.dataXC());
		}
		else
		{	if(E_n) //need gradient
			{	if(hasEnergy()) xc_lda_exc_vxc(&func, N, n, eTemp.dataXC(), E_nTemp.dataXC());
				else xc_lda_vxc(&func, N, n, E_nTemp.dataXC());
			}
			else if(hasEnergy()) xc_lda_exc(&func, N, n, eTemp.dataXC());
		}
		//Accumulate onto final results
		callXC(eblas_daxpy)(N, 1., eTemp.dataXC(), 1, e, 1);
		if(E_n)
		{	callXC(eblas_daxpy)(Nn, 1., E_nTemp.dataXC(), 1, E_n, 1);
			if(needsSigma()) callXC(eblas_daxpy)(Nsigma, 1., E_sigmaTemp.dataXC(), 1, E_sigma, 1);
			if(needsLap()) callXC(eblas_daxpy)(Nn, 1., E_lapTemp.dataXC(), 1, E_lap, 1);
			if(needsTau()) callXC(eblas_daxpy)(Nn, 1., E_tauTemp.dataXC(), 1, E_tau, 1);
		}
	}
	
	static void evaluate_thread(int iStart, int iStop, const FunctionalLibXC* func, int iOffset,
		int nCount, const double* n, const double* sigma, const double* lap, const double* tau,
		double* e, double* E_n, double* E_sigma, double* E_lap, double* E_tau)
	{
		int offs_e = (iOffset+iStart);
		int offs_n = offs_e * nCount;
		int offs_sigma = offs_e * (2*nCount-1);
		int N = iStop-iStart; if(!N) return;
		#define OFFSET(ptr,offset) ((ptr) ? ((ptr)+(offset)) : 0)
		func->evaluate(nCount, N, OFFSET(n,offs_n), OFFSET(sigma,offs_sigma), OFFSET(lap,offs_n), OFFSET(tau,offs_n),
			OFFSET(e,offs_e), OFFSET(E_n,offs_n), OFFSET(E_sigma,offs_sigma), OFFSET(E_lap,offs_n), OFFSET(E_tau,offs_n) );
		#undef OFFSET
	}
	
	void evaluateSub(int nCount, int iStart, int iStop,
		const double* n, const double* sigma, const double* lap, const double* tau,
		double* e, double* E_n, double* E_sigma, double* E_lap, double* E_tau) const
	{
		int N = iStop-iStart; if(!N) return;
		threadLaunch(onGpuXC ? 1 : nProcsAvailable,
			FunctionalLibXC::evaluate_thread, N, this, iStart,
			nCount, n, sigma, lap, tau, e, E_n, E_sigma, E_lap, E_tau);
	}
};

//! Convert a collection of scalar fields into an interleaved vector field.
//! result can be freed using delete[]
template<unsigned M> ManagedArray<double> transpose(const ScalarFieldArray& in)
{	assert(in.size()==M);
	const unsigned N = in[0]->nElem;
	ManagedArray<double> out;
	init_zero(out, M*N);
	for(unsigned m=0; m<M; m++)
		callXC(eblas_daxpy)(N, 1., in[m]->dataXC(), 1, out.dataXC()+m, M);
	return out;
}

//! Convert an interleaved vector field to a collection of scalar fields
template<unsigned M> void transpose(ManagedArray<double>& in, ScalarFieldArray& out)
{	assert(out.size()==M);
	const unsigned N = out[0]->nElem;
	for(unsigned m=0; m<M; m++)
	{	callXC(eblas_zero)(N, out[m]->dataXC());
		callXC(eblas_daxpy)(N, 1., in.dataXC()+m, M, out[m]->dataXC(), 1);
	}
}

#endif //LIBXC_ENABLED

//----------------------- Functional List --------------------

struct FunctionalList
{	std::vector<std::shared_ptr<Functional> > internal; //!<Functionals with an internal implementation
	void add(LDA_Variant variant, double scaleFac=1.0)
	{	internal.push_back(std::make_shared<FunctionalLDA>(variant, scaleFac));
	}
	void add(GGA_Variant variant, double scaleFac=1.0, double param=0.0)
	{	internal.push_back(std::make_shared<FunctionalGGA>(variant, scaleFac, param));
	}
	void add(mGGA_Variant variant, double scaleFac=1.0)
	{	internal.push_back(std::make_shared<FunctionalMGGA>(variant, scaleFac));
	}
	
	#ifdef LIBXC_ENABLED
	std::vector<std::shared_ptr<FunctionalLibXC> > libXC; //!<Functionals which use LibXC for evaluation
	void add(int xcCode, const char* name)
	{	if(xcCode == -2) { logPrintf("No exchange.\n"); return; }
		if(xcCode == -1) { logPrintf("No correlation.\n"); return; }
		libXC.push_back(std::make_shared<FunctionalLibXC>(xcCode, name));
	}
	#endif
};


//-------------- ExCorr members ----------------

extern EnumStringMap<ExCorrType> exCorrTypeMap;

ExCorr::ExCorr(ExCorrType exCorrType, KineticType kineticType) : exCorrType(exCorrType), kineticType(kineticType), xcName(exCorrTypeMap.getString(exCorrType)),
exxScale(0.), exxOmega(0.), exxScaleOverride(0.), exxOmegaOverride(0.),
functionals(std::make_shared<FunctionalList>())
#ifdef LIBXC_ENABLED
, xcExchange(0), xcCorr(0), xcExcorr(0), xcKinetic(0)
#endif
{
}

void ExCorr::setup(const Everything& everything)
{	e = &everything;
	
	string citeReason = xcName + " exchange-correlation functional";

	switch(exCorrType)
	{
		#ifdef LIBXC_ENABLED
		case ExCorrLibXC:
		{	if(xcExcorr)
			{	functionals->add(xcExcorr, "exchange-correlation");
				exxScale = functionals->libXC.back()->exxScale(); //set exact exchange factor
				exxOmega = functionals->libXC.back()->exxOmega(); //set exact exchange screening parameter
			}
			else
			{	functionals->add(xcExchange, "exchange");
				if(xcExchange > 0)
				{	exxScale = functionals->libXC.back()->exxScale(); //set exact exchange factor
					exxOmega = functionals->libXC.back()->exxOmega(); //set exact exchange screening parameter
				}
				functionals->add(xcCorr, "correlation");
			}
			if(exxScaleOverride) die("Exact-exchange scale factor cannot be overriden for LibXC functionals.\n")
			if(exxOmegaOverride) die("Exact-exchange screening parameter cannot be overriden for LibXC functionals.\n")
			break;
		}
		#endif //LIBXC_ENABLED
		
		case ExCorrLDA_PZ:
			functionals->add(LDA_X_Slater);
			functionals->add(LDA_C_PZ);
			Citations::add(citeReason, "J.P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981)");
			break;
		case ExCorrLDA_PW:
			functionals->add(LDA_X_Slater);
			functionals->add(LDA_C_PW);
			Citations::add(citeReason, "J.P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)");
			break;
		case ExCorrLDA_PW_prec:
			functionals->add(LDA_X_Slater);
			functionals->add(LDA_C_PW_prec);
			Citations::add(citeReason, "J.P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)");
			break;
		case ExCorrLDA_VWN:
			functionals->add(LDA_X_Slater);
			functionals->add(LDA_C_VWN);
			Citations::add(citeReason, "S.H. Vosko, L. Wilk and M. Nusair, Can. J. Phys. 58, 1200 (1980)");
			break;
		case ExCorrLDA_Teter:
			functionals->add(LDA_XC_Teter);
			Citations::add(citeReason, "S. Goedecker, M. Teter and J. Hutter, Phys. Rev. B 54, 1703 (1996)");
			break;
		case ExCorrGGA_PBE:
			functionals->add(GGA_X_PBE);
			functionals->add(GGA_C_PBE);
			Citations::add(citeReason, "J.P. Perdew, K. Burke and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)");
			break;
		case ExCorrGGA_PBEsol:
			functionals->add(GGA_X_PBEsol);
			functionals->add(GGA_C_PBEsol);
			Citations::add(citeReason, "J.P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008)");
			break;
		case ExCorrGGA_PW91:
			functionals->add(GGA_X_PW91);
			functionals->add(GGA_C_PW91);
			Citations::add(citeReason, "J.P. Perdew et al., Phys. Rev. B 46, 6671 (1992)");
			break;
		case ExCorrMGGA_TPSS:
			functionals->add(mGGA_X_TPSS);
			functionals->add(mGGA_C_TPSS);
			Citations::add(citeReason, "J. Tao, J.P. Perdew, V.N. Staroverov and G. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)");
			break;
		case ExCorrMGGA_revTPSS:
			functionals->add(mGGA_X_revTPSS);
			functionals->add(mGGA_C_revTPSS);
			Citations::add(citeReason, "J.P. Perdew et al., Phys. Rev. Lett. 103, 026403 (2009)");
			break;
		case ExCorrORB_GLLBsc:
			if(e->eInfo.spinType == SpinVector)
				die("GLLLB-sc functional not implemented for noncollinear spin-polarized calculations.\n");
			functionals->add(GGA_X_GLLBsc);
			orbitalDep = std::make_shared<ExCorr_OrbitalDep_GLLBsc>(*e);
			functionals->add(GGA_C_PBEsol);
			Citations::add(citeReason, "M. Kuisma, J. Ojanen, J. Enkovaara and T. T. Rantala, Phys. Rev. B 82, 115106 (2010)");
			break;
		case ExCorrPOT_LB94:
			functionals->add(LDA_X_Slater);
			functionals->add(LDA_C_PZ);
			functionals->add(GGA_X_LB94);
			Citations::add(citeReason, "R. van Leeuwen and E. J. Baerends, Phys. Rev. A 49, 2421 (1994)");
			break;
		case ExCorrHYB_PBE0:
			exxScale = exxScaleOverride ? exxScaleOverride : 1./4;
			functionals->add(GGA_X_PBE, 1.-exxScale);
			functionals->add(GGA_C_PBE);
			Citations::add(citeReason, "M. Ernzerhof and G. E. Scuseria, J. Chem. Phys. 110, 5029 (1999)");
			break;
		case ExCorrHYB_HSE06:
			exxOmega = exxOmegaOverride ? exxOmegaOverride : 0.11;
			exxScale = exxScaleOverride ? exxScaleOverride : 1./4;
			functionals->add(GGA_X_wPBE_SR, -exxScale, exxOmega);
			functionals->add(GGA_X_wPBE_SR, 1.0, 0.0);
			functionals->add(GGA_C_PBE);
			Citations::add(citeReason, "A.V. Krukau, O.A. Vydrov, A.F. Izmaylov and G.E. Scuseria, J. Chem. Phys. 125, 224106 (2006)");
			break;
		case ExCorrHYB_HSE12:
			exxOmega = exxOmegaOverride ? exxOmegaOverride : 0.185/Angstrom;
			exxScale = exxScaleOverride ? exxScaleOverride : 0.313;
			functionals->add(GGA_X_wPBE_SR, -exxScale, exxOmega);
			functionals->add(GGA_X_wPBE_SR, 1.0, 0.0);
			functionals->add(GGA_C_PBE);
			Citations::add(citeReason, "J.E. Moussa, P.A. Schultz and J.R. Chelikowsky, J. Chem. Phys. 136, 204117 (2012)");
			break;
		case ExCorrHYB_HSE12s:
			exxOmega = exxOmegaOverride ? exxOmegaOverride : 0.408/Angstrom;
			exxScale = exxScaleOverride ? exxScaleOverride : 0.425;
			functionals->add(GGA_X_wPBE_SR, -exxScale, exxOmega);
			functionals->add(GGA_X_wPBE_SR, 1.0, 0.0);
			functionals->add(GGA_C_PBE);
			Citations::add(citeReason, "J.E. Moussa, P.A. Schultz and J.R. Chelikowsky, J. Chem. Phys. 136, 204117 (2012)");
			break;
		case ExCorrHF:
			exxScale = 1.;
			break;
	}
	
	if(exxScaleOverride && exxScale!=exxScaleOverride)
		die("Exact-exchange scale factor override is only allowed for hybrid functionals.\n")
	if(exxOmegaOverride && exxOmega!=exxOmegaOverride)
		die("Exact-exchange screening parameter override is only allowed for screened hybrid functionals.\n")
	
	if(exxScale)
	{	logPrintf("Will include %lg x ", exxScale);
		if(!exxOmega) logPrintf("exact exchange.\n");
		else logPrintf("screened exact exchange with range-parameter %lg\n", exxOmega);
	}
	
	switch(kineticType)
	{	case KineticNone:
			break;
		case KineticTF:
			functionals->add(LDA_KE_TF);
			Citations::add("Thomas-Fermi kinetic energy functional",
				"L.H. Thomas, Proc. Cambridge Phil. Soc. 23, 542 (1927)\n"
				"E. Fermi, Rend. Accad. Naz. Lincei 6, 602 (1927)");
			break;
		case KineticVW:
			functionals->add(LDA_KE_TF);
			functionals->add(GGA_KE_VW,1.);
			Citations::add("Thomas-Fermi-von-Weisacker kinetic energy functional",
				"C.F.v. Weizsacker, Z. Phys. 96, 431 (1935)");
			break;
		case KineticPW91:
			functionals->add(GGA_KE_PW91);
			Citations::add("PW91K kinetic energy functional",
				"A. Lembarki and H. Chermette, Phys. Rev. A 50, 5328 (1994)");
			break;
		#ifdef LIBXC_ENABLED
		case KineticLibXC:
			functionals->add(xcKinetic, "kinetic");
			break;
		#endif //LIBXC_ENABLED
	}
}


string ExCorr::getName() const
{	return xcName;
}

double ExCorr::exxFactor() const
{	return exxScale;
}

double ExCorr::exxRange() const
{	return exxOmega;
}

bool ExCorr::needsKEdensity() const
{	for(auto func: functionals->internal)
		if(func->needsTau())
			return true;
	#ifdef LIBXC_ENABLED
	for(auto func: functionals->libXC)
		if(func->needsTau())
			return true;
	#endif
	return false;
}

bool ExCorr::hasEnergy() const
{	for(auto func: functionals->internal)
		if(!func->hasEnergy())
			return false;
	#ifdef LIBXC_ENABLED
	for(auto func: functionals->libXC)
		if(!func->hasEnergy())
			return false;
	#endif
	return true;
}

//! Extract a std::vector of data pointers from a VectorField array, along a specific Cartesian direction
template<typename T> std::vector<typename T::DataType*> dataPref(std::vector<ScalarFieldMultiplet<T,3> >& x, int iDir)
{	std::vector<typename T::DataType*> xData(x.size());
	for(unsigned s=0; s<x.size(); s++)
		xData[s] = x[s][iDir] ? x[s][iDir]->dataPref() : 0;
	return xData;
}

//! Extract a std::vector of const data pointers from a VectorField array, along a specific Cartesian direction
template<typename T> std::vector<const typename T::DataType*> constDataPref(const std::vector<ScalarFieldMultiplet<T,3> >& x, int iDir)
{	std::vector<const typename T::DataType*> xData(x.size());
	for(unsigned s=0; s<x.size(); s++)
		xData[s] = x[s][iDir] ? x[s][iDir]->dataPref() : 0;
	return xData;
}

//Return whether a functional should be included.
//Die if the masks are incompatible: eg. requesting X only from a combined XC functional
template<typename Func> bool shouldInclude(const std::shared_ptr<Func>& functional, const IncludeTXC& includeTXC)
{	bool T = functional->hasKinetic();
	bool X = functional->hasExchange();
	bool C = functional->hasCorrelation();
	bool hasNeeded = (includeTXC.T && T) || (includeTXC.X && X) || (includeTXC.C && C);
	bool hasUnneeded = (!includeTXC.T && T) || (!includeTXC.X && X) || (!includeTXC.C && C);
	if(hasNeeded && hasUnneeded)
	{	string combination, spacer;
		if(T) { combination += spacer + " kinetic"; spacer="-"; }
		if(X) { combination += spacer + " exchange"; spacer="-"; }
		if(C) { combination += spacer + " correlation"; spacer="-"; }
		die("ExCorr cannot evaluate only some parts of combined %s functional.\n", combination.c_str());
	}
	return hasNeeded;
}

double ExCorr::operator()(const ScalarFieldArray& n, ScalarFieldArray* Vxc, IncludeTXC includeTXC,
		const ScalarFieldArray* tauPtr, ScalarFieldArray* Vtau, matrix3<>* Exc_RRT) const
{
	static StopWatch watch("ExCorrTotal"), watchComm("ExCorrCommunication"), watchFunc("ExCorrFunctional");
	watch.start();
	
	const int nInCount = n.size(); assert(nInCount==1 || nInCount==2 || nInCount==4);
	const int nCount = std::min(nInCount, 2); //Number of spin-densities used in the parametrization of the functional
	const int sigmaCount = 2*nCount-1;
	const GridInfo& gInfo = n[0]->gInfo;
	
	//------- Prepare inputs, allocate outputs -------
	
	//Energy density per volume:
	ScalarField E; nullToZero(E, gInfo);
	
	//Gradient w.r.t spin densities:
	bool needGradients = (Vxc or Exc_RRT); //need gradient propagation (for Vxc/Vtau, or for Exc_RRT)
	if(Vxc) Vxc->clear();
	ScalarFieldArray E_n(nCount);
	if(needGradients) nullToZero(E_n, gInfo);
	
	//Check for GGAs and meta GGAs:
	bool needsSigma = false, needsTau=false, needsLap=false;
	for(auto func: functionals->internal)
		if(shouldInclude(func, includeTXC))
		{	needsSigma |= func->needsSigma();
			needsLap |= func->needsLap();
			needsTau |= func->needsTau();
		}
	#ifdef LIBXC_ENABLED
	for(auto func: functionals->libXC)
		if(shouldInclude(func, includeTXC))
		{	needsSigma |= func->needsSigma();
			needsLap |= func->needsLap();
			needsTau |= func->needsTau();
		}
	#endif
	
	//Calculate spatial gradients for GGA (if needed)
	std::vector<VectorField> Dn(nInCount);
	int iDirStart, iDirStop;
	TaskDivision(3, mpiWorld).myRange(iDirStart, iDirStop);
	if(needsSigma)
	{	//Compute the gradients of the (spin-)densities:
		for(int s=0; s<nInCount; s++)
		{	const ScalarFieldTilde Jn = J(n[s]);
			for(int i=iDirStart; i<iDirStop; i++)
				Dn[s][i] = I(D(Jn,i));
		}
	}
	
	//Additional inputs/outputs for MGGAs (Laplacian, orbital KE and gradients w.r.t those)
	ScalarFieldArray lap(nInCount), E_lap(nCount);
	if(needsLap)
	{	//Compute laplacian
		for(int s=0; s<nInCount; s++)
			lap[s] = (1./gInfo.detR) * I(L(J(n[s])));
		//Allocate gradient w.r.t laplacian if required
		if(needGradients) nullToZero(E_lap, gInfo);
	}
	ScalarFieldArray tau(nInCount), E_tau(nCount);
	if(needsTau)
	{	//make sure orbital KE density has been provided 
		assert(tauPtr);
		tau = *tauPtr;
		//allocate gradients w.r.t KE density if required
		if(Vxc)
		{	assert(Vtau); //if computing gradients, all gradients must be computed
			Vtau->clear();
		}
		if(needGradients) nullToZero(E_tau, gInfo);
	}
	
	//Transform to local spin-diagonal basis (noncollinear magnetism mode only)
	ScalarFieldArray nCapped(nCount), lapIn(nCount), tauIn(nCount);
	std::vector<VectorField> DnIn(nCount);
	if(nCount != nInCount)
	{	assert(nCount==2); assert(nInCount==4);
		std::swap(DnIn, Dn);
		std::swap(lapIn, lap);
		std::swap(tauIn, tau);
		//Density:
		nullToZero(nCapped, gInfo);
		callPref(spinDiagonalize)(gInfo.nr, constDataPref(n), constDataPref(n),  dataPref(nCapped));
		//Spatial gradients:
		if(needsSigma)
		{	for(int i=iDirStart; i<iDirStop; i++)
			{	for(int s=0; s<nCount; s++) nullToZero(Dn[s][i], gInfo);
				callPref(spinDiagonalize)(gInfo.nr, constDataPref(n), constDataPref(DnIn,i), dataPref(Dn,i));
			}
		}
		//Laplacian:
		if(needsLap)
		{	nullToZero(lap, gInfo);
			callPref(spinDiagonalize)(gInfo.nr, constDataPref(n), constDataPref(lapIn),  dataPref(lap));
		}
		//KE density:
		if(needsTau)
		{	nullToZero(tau, gInfo);
			callPref(spinDiagonalize)(gInfo.nr, constDataPref(n), constDataPref(tauIn),  dataPref(tau));
		}
	}
	
	//Cap negative densities to 0:
	if(!nCapped[0]) nCapped = clone(n);
	double nMin, nMax;
	for(int s=0; s<nCount; s++)
		callPref(eblas_capMinMax)(gInfo.nr, nCapped[s]->dataPref(), nMin, nMax, 0.);

	//Compute the required contractions for GGA:
	ScalarFieldArray sigma(sigmaCount), E_sigma(sigmaCount);
	if(needsSigma)
	{	for(int s1=0; s1<nCount; s1++)
			for(int s2=s1; s2<nCount; s2++)
			{	for(int i=iDirStart; i<iDirStop; i++)
					sigma[s1+s2] += Dn[s1][i] * Dn[s2][i];
				watchComm.start();
				nullToZero(sigma[s1+s2], gInfo);
				sigma[s1+s2]->allReduceData(mpiWorld, MPIUtil::ReduceSum);
				watchComm.stop();
			}
		//Allocate gradient if required:
		if(needGradients) nullToZero(E_sigma, gInfo, sigmaCount);
	}
	
	#ifdef LIBXC_ENABLED
	//------------------ Evaluate LibXC functionals ---------------
	if(functionals->libXC.size())
	{	//Prepare input/output data on the CPU in transposed order (spins contiguous)
		double *eData = E->dataXC(), *nData=0, *sigmaData=0, *lapData=0, *tauData=0;
		double *E_nData=0, *E_sigmaData=0, *E_lapData=0, *E_tauData=0;
		ManagedArray<double> nArr, sigmaArr, lapArr, tauArr, E_nArr, E_sigmaArr, E_lapArr, E_tauArr;
		if(nCount == 1)
		{	nData = nCapped[0]->dataXC();
			if(needsSigma) sigmaData = sigma[0]->dataXC();
			if(needsLap) lapData = lap[0]->dataXC();
			if(needsTau) tauData = tau[0]->dataXC();
			if(needGradients)
			{	E_nData = E_n[0]->dataXC();
				if(needsSigma) E_sigmaData = E_sigma[0]->dataXC();
				if(needsLap) E_lapData = E_lap[0]->dataXC();
				if(needsTau) E_tauData = E_tau[0]->dataXC();
			}
		}
		else //Need to interleave input spin-vector fields:
		{	nArr = transpose<2>(nCapped); nData = nArr.dataXC();
			if(needsSigma) { sigmaArr = transpose<3>(sigma); sigmaData = sigmaArr.dataXC(); }
			if(needsLap) { lapArr = transpose<2>(lap); lapData = lapArr.dataXC(); }
			if(needsTau) { tauArr = transpose<2>(tau); tauData = tauArr.dataXC(); }
			if(needGradients)
			{	init_zero(E_nArr, 2*gInfo.nr); E_nData = E_nArr.dataXC();
				if(needsSigma) { init_zero(E_sigmaArr, 3*gInfo.nr); E_sigmaData = E_sigmaArr.dataXC(); }
				if(needsLap) { init_zero(E_lapArr, 2*gInfo.nr); E_lapData = E_lapArr.dataXC(); }
				if(needsTau) { init_zero(E_tauArr, 2*gInfo.nr); E_tauData = E_tauArr.dataXC(); }
			}
		}
		
		//Calculate all the required functionals:
		watchFunc.start();
		for(auto func: functionals->libXC)
			if(shouldInclude(func, includeTXC))
				func->evaluateSub(nCount, gInfo.irStart, gInfo.irStop, nData, sigmaData, lapData, tauData,
					eData, E_nData, E_sigmaData, E_lapData, E_tauData);
		watchFunc.stop();
		
		//Uninterleave spin-vector field results:
		if(nCount != 1)
		{	if(needGradients)
			{	transpose<2>(E_nArr, E_n);
				if(needsSigma) transpose<3>(E_sigmaArr, E_sigma);
				if(needsLap) transpose<2>(E_lapArr, E_lap);
				if(needsTau) transpose<2>(E_tauArr, E_tau);
			}
		}
	
		//Convert per-particle energy to energy density per volume
		E = E * (nCount==1 ? nCapped[0] : nCapped[0]+nCapped[1]);
	}
	#endif //LIBXC_ENABLED
	
	//---------------- Compute internal functionals ----------------
	watchFunc.start();
	for(auto func: functionals->internal)
		if(shouldInclude(func, includeTXC))
			func->evaluateSub(gInfo.irStart, gInfo.irStop,
				constDataPref(nCapped), constDataPref(sigma), constDataPref(lap), constDataPref(tau),
				E->dataPref(), dataPref(E_n), dataPref(E_sigma), dataPref(E_lap), dataPref(E_tau));
	watchFunc.stop();
	
	//Cleanup unneeded derived quantities (free memory before starting communications and gradient propagation)
	double Exc = integral(E); E = 0; //note Exc accumulated over processes below in communication block
	nCapped.clear();
	sigma.clear();
	lap.clear();
	tau.clear();
	
	//---------------- Collect results over processes ----------------
	watchComm.start();
	mpiWorld->allReduce(Exc, MPIUtil::ReduceSum);
	for(ScalarField& x: E_n) if(x) x->allReduceData(mpiWorld, MPIUtil::ReduceSum);
	for(ScalarField& x: E_sigma) if(x) x->allReduceData(mpiWorld, MPIUtil::ReduceSum);
	for(ScalarField& x: E_lap) if(x) x->allReduceData(mpiWorld, MPIUtil::ReduceSum);
	for(ScalarField& x: E_tau) if(x) x->allReduceData(mpiWorld, MPIUtil::ReduceSum);
	watchComm.stop();

	//--------------- Gradient propagation ---------------------
	if(needGradients)
	{	//Change gradients from diagonal to spin-density-matrix if necessary
		if(nCount != nInCount)
		{	//Density:
			{	ScalarFieldArray E_nIn(nInCount); nullToZero(E_nIn, gInfo);
				callPref(spinDiagonalizeGrad)(gInfo.nr, constDataPref(n), constDataPref(n), constDataPref(E_n), dataPref(E_nIn), dataPref(E_nIn));
				std::swap(E_nIn, E_n);
			}
			//KE density:
			if(needsTau)
			{	ScalarFieldArray E_tauIn(nInCount); nullToZero(E_tauIn, gInfo);
				callPref(spinDiagonalizeGrad)(gInfo.nr, constDataPref(n), constDataPref(tauIn), constDataPref(E_tau), dataPref(E_n), dataPref(E_tauIn));
				std::swap(E_tauIn, E_tau);
			}
			else E_tau.resize(nInCount);
			//Laplacian:
			if(needsLap)
			{	ScalarFieldArray E_lapIn(nInCount); nullToZero(E_lapIn, gInfo);
				callPref(spinDiagonalizeGrad)(gInfo.nr, constDataPref(n), constDataPref(lapIn), constDataPref(E_lap), dataPref(E_n), dataPref(E_lapIn));
				std::swap(E_lapIn, E_lap);
				lapIn.clear();
			}
		}

		//Propagate Laplacian contribution to density
		if(needsLap)
		{	for(int s=0; s<nInCount; s++)
			{	E_n[s] += Jdag((1./gInfo.detR) * L(Idag(E_lap[s])));
				if(Exc_RRT) *Exc_RRT += Lstress(J(n[s]), J(E_lap[s]));
			}
			E_lap.clear();
		}

		//Propagate spatial gradient contribution to density
		if(needsSigma)
		{	ScalarFieldTildeArray E_nTilde(nInCount); //contribution to the potential in fourier space
			matrix3<> Esigma_RRT; //stress contribution through gradients
			std::vector<VectorField> DnAll(nInCount); //gradients of all density components required for stress calculation
			if(Exc_RRT)
			{	for(int s=0; s<nInCount; s++)
				{	const ScalarFieldTilde Jn = J(n[s]);
					for(int i=0; i<3; i++)
						DnAll[s][i] = (i>=iDirStart and i<iDirStop and nInCount==nCount) ? Dn[s][i] : I(D(Jn,i));
				}
			}
			for(int i=iDirStart; i<iDirStop; i++)
			{	//Propagate from contraction sigma to the spatial derivatives
				ScalarFieldArray E_Dni(nCount);
				for(int s1=0; s1<nCount; s1++)
					for(int s2=s1; s2<nCount; s2++)
					{	if(s1==s2) E_Dni[s1] += 2*(E_sigma[s1+s2] * Dn[s1][i]);
						else
						{	E_Dni[s1] += E_sigma[s1+s2] * Dn[s2][i];
							E_Dni[s2] += E_sigma[s1+s2] * Dn[s1][i];
						}
					}
				//Convert from diagonal to spin-density-matrix if necessary
				if(nCount != nInCount)
				{	ScalarFieldArray E_DniIn(nInCount); nullToZero(E_DniIn, gInfo);
					callPref(spinDiagonalizeGrad)(gInfo.nr, constDataPref(n), constDataPref(DnIn,i), constDataPref(E_Dni), dataPref(E_n), dataPref(E_DniIn));
					std::swap(E_DniIn, E_Dni);
				}
				//Propagate to E_nTilde:
				for(int s=0; s<nInCount; s++)
					E_nTilde[s] -= D(Idag(E_Dni[s]), i);
				//Propagate to lattice derivative:
				if(Exc_RRT)
				{	for(int s=0; s<nInCount; s++)
						for(int j=0; j<3; j++)
							Esigma_RRT(i,j) -= dot(E_Dni[s], DnAll[s][j]) * gInfo.dV;
				}
			}
			//Accumulate over processes:
			for(int s=0; s<nInCount; s++)
			{	watchComm.start();
				nullToZero(E_nTilde[s], gInfo);
				E_nTilde[s]->allReduceData(mpiWorld, MPIUtil::ReduceSum);
				watchComm.stop();
				E_n[s] += Jdag(E_nTilde[s]);
			}
			if(Exc_RRT)
			{	mpiWorld->allReduce(Esigma_RRT, MPIUtil::ReduceSum);
				*Exc_RRT += Esigma_RRT;
			}
		}
	}
	
	if(Vxc) *Vxc = E_n;
	if(Vtau) *Vtau = E_tau;
	watch.stop();
	return Exc;
}

//Unpolarized wrapper to above function:
double ExCorr::operator()(const ScalarField& n, ScalarField* Vxc, IncludeTXC includeTXC,
		const ScalarField* tau, ScalarField* Vtau, matrix3<>* Exc_RRT) const
{	ScalarFieldArray VxcArr(1), tauArr(1), VtauArr(1);
	if(tau) tauArr[0] = *tau;
	double Exc =  (*this)(ScalarFieldArray(1, n), Vxc ? &VxcArr : 0, includeTXC,
		tau ? &tauArr :0, Vtau ? &VtauArr : 0, Exc_RRT);
	if(Vxc) *Vxc = VxcArr[0];
	if(Vtau) *Vtau = VtauArr[0];
	return Exc;
}

inline void setMask(size_t iStart, size_t iStop, const double* n, double* mask, double nCut)
{	for(size_t i=iStart; i<iStop; i++) mask[i] = (n[i]<nCut ? 0. : 1.);
}

void ExCorr::getSecondDerivatives(const ScalarField& n, ScalarField& e_nn, ScalarField& e_sigma, ScalarField& e_nsigma, ScalarField& e_sigmasigma, double nCut, ScalarField* sigma_alt) const
{
	//Check for GGAs and meta GGAs:
	bool needsSigma = false, needsTau=false, needsLap=false;
	for(auto func: functionals->internal)
		if(!func->hasKinetic())
		{	needsSigma |= func->needsSigma();
			needsLap |= func->needsLap();
			needsTau |= func->needsTau();
		}
	#ifdef LIBXC_ENABLED
	for(auto func: functionals->libXC)
		if(!func->hasKinetic())
		{	needsSigma |= func->needsSigma();
			needsLap |= func->needsLap();
			needsTau |= func->needsTau();
		}
	#endif
	
	if(needsTau || needsLap) die("Second derivatives implemented only for LDAs and GGAs.\n");
	
	const double eps = 1e-7; //Order sqrt(double-precision epsilon)
	const double scalePlus = 1.+eps;
	const double scaleMinus = 1.-eps;
	const ScalarField nPlus = scalePlus * n;
	const ScalarField nMinus = scaleMinus * n;
	const GridInfo& gInfo = n->gInfo;
	
	//Compute mask to zero out low density regions
	ScalarField mask(ScalarFieldData::alloc(gInfo));
	threadLaunch(setMask, gInfo.nr, n->data(), mask->data(), nCut);
	
	//Compute gradient-squared for GGA
	ScalarField sigma, sigmaPlus, sigmaMinus;
	if(needsSigma)
	{	sigma = sigma_alt ? *sigma_alt : lengthSquared(gradient(n));
		sigmaPlus = scalePlus * sigma;
		sigmaMinus = scaleMinus * sigma;
	}
	
	//Configurations of n and sigma, and the gradients w.r.t them:
	struct Config
	{	const ScalarField *n, *sigma;
		ScalarField e_n, e_sigma;
	};
	std::vector<Config> configs(5);
	configs[0].n = &n;      configs[0].sigma = &sigma;      //original point
	configs[1].n = &nPlus;  configs[1].sigma = &sigma;      // + dn
	configs[2].n = &nMinus; configs[2].sigma = &sigma;      // - dn
	configs[3].n = &n;      configs[3].sigma = &sigmaPlus;  // + dsigma
	configs[4].n = &n;      configs[4].sigma = &sigmaMinus; // - dsigma
	
	//Compute the gradients at all the configurations:
	ScalarField eTmp; nullToZero(eTmp, gInfo); //temporary energy return value (ignored)
	for(int i=0; i<(needsSigma ? 5 : 3); i++)
	{	Config& c = configs[i];
		std::vector<const double*> nData(1), sigmaData(1), lapData(1), tauData(1);
		std::vector<double*> e_nData(1), e_sigmaData(1), e_lapData(1), e_tauData(1);
		double* eData = eTmp->dataPref();
		nData[0] = (*c.n)->dataPref();
		nullToZero(c.e_n, gInfo);
		e_nData[0] = c.e_n->dataPref();
		if(needsSigma)
		{	sigmaData[0] = (*c.sigma)->dataPref();
			nullToZero(c.e_sigma, gInfo);
			e_sigmaData[0] = c.e_sigma->dataPref();
		}
		#ifdef LIBXC_ENABLED
		//Compute LibXC functionals:
		for(auto func: functionals->libXC)
			if(!func->hasKinetic())
				func->evaluate(1, gInfo.nr, nData[0], sigmaData[0], lapData[0], tauData[0],
					eData, e_nData[0], e_sigmaData[0], e_lapData[0], e_tauData[0]);
		#endif
		//Compute internal functionals:
		for(auto func: functionals->internal)
			if(!func->hasKinetic())
				func->evaluate(gInfo.nr, nData, sigmaData, lapData, tauData,
					eData, e_nData, e_sigmaData, e_lapData, e_tauData);
	}
	
	//Compute finite difference derivatives:
	ScalarField nDen = (0.5/eps) * inv(n) * mask;
	e_nn = nDen * (configs[1].e_n - configs[2].e_n);
	if(needsSigma)
	{	ScalarField sigmaDen = (0.5/eps) * inv(sigma) * mask;
		e_sigma = configs[0].e_sigma*mask; //First derivative available analytically
		e_nsigma = 0.5*(nDen * (configs[1].e_sigma - configs[2].e_sigma) + sigmaDen * (configs[3].e_n - configs[4].e_n));
		e_sigmasigma = sigmaDen * (configs[3].e_sigma - configs[4].e_sigma);
	}
	else
	{	e_sigma = 0;
		e_nsigma = 0;
		e_sigmasigma = 0;
	}
}

bool ExCorr::needFiniteDifference_dVxc() const
{	bool needsTau=false, needsLap=false;
	for(auto func: functionals->internal)
		if(shouldInclude(func, false))
		{	needsLap |= func->needsLap();
			needsTau |= func->needsTau();
		}
	return needsLap || needsTau || (e->eVars.n.size() > 1);
}

void ExCorr::get_dVxc(const ScalarFieldArray& n, ScalarFieldArray* dVxc, IncludeTXC includeTXC,
		const ScalarFieldArray* tauPtr, ScalarFieldArray* Vtau, const ScalarFieldArray& dn) const
{
	const int nInCount = n.size(); assert(nInCount==1 || nInCount==2 || nInCount==4);
	const int nCount = std::min(nInCount, 2); //Number of spin-densities used in the parametrization of the functional
	const int sigmaCount = 2*nCount-1;
	const GridInfo& gInfo = n[0]->gInfo;

	//------- Prepare inputs, allocate outputs -------

	//Energy density per volume:
	ScalarField E; nullToZero(E, gInfo);

	//Gradient w.r.t spin densities:
	ScalarFieldArray dVxcOut(nCount);
	nullToZero(dVxcOut, gInfo);
	ScalarFieldArray E_n(nCount);
	nullToZero(E_n, gInfo);

	//Check for GGAs and meta GGAs:
	bool needsSigma = false;
	for(auto func: functionals->internal)
		if(shouldInclude(func, includeTXC))
			needsSigma |= func->needsSigma();

	if(needFiniteDifference_dVxc())
	{	ScalarFieldArray nplusdn, Vxc, VxcplusdVxc;
		double h = nrm2(n[0])/nrm2(dn[0]) * 1e-7;
		nplusdn = n+h*dn;
		(*this)(n, &Vxc, includeTXC, tauPtr, Vtau);
		(*this)(nplusdn, &VxcplusdVxc, includeTXC, tauPtr, Vtau);
		*dVxc = (VxcplusdVxc-Vxc)*(1/h);
		return;
	}

	const PerturbationInfo& pInfo = e->pertInfo;
	dVxcOut[0] = pInfo.e_nn_cached * dn[0];
	int iDirStart, iDirStop;
	TaskDivision(3, mpiWorld).myRange(iDirStart, iDirStop);
	if(needsSigma)
	{	ScalarFieldArray dsigma(sigmaCount), tmp(nCount);
		VectorField IDJdn;
		nullToZero(dsigma, gInfo, sigmaCount);
		nullToZero(tmp, gInfo, nCount);
		
		for(int i=iDirStart; i<iDirStop; i++) {
			IDJdn[i] = I(D(J(dn[0]),i));
			dsigma[0] += 2*clone(IDJdn[i])*pInfo.IDJn_cached[i];
		}
		dsigma[0]->allReduceData(mpiWorld, MPIUtil::ReduceSum);
		
		for(int i=iDirStart; i<iDirStop; i++) {
			ScalarField intermediate = IDJdn[i]*pInfo.e_sigma_cached;
			intermediate += pInfo.IDJn_cached[i]*(pInfo.e_nsigma_cached*dn[0]);
			intermediate += pInfo.IDJn_cached[i]*(pInfo.e_sigmasigma_cached*dsigma[0]);
			tmp[0] -= 2*I(D(J(intermediate),i));
		}
		dVxcOut[0] += pInfo.e_nsigma_cached*dsigma[0];
		tmp[0]->allReduceData(mpiWorld, MPIUtil::ReduceSum);
		dVxcOut[0] += tmp[0];
	}
	*dVxc = dVxcOut;
}
