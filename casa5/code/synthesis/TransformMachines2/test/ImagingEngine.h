// WBAwp, nW,
// std::ref(skyImage),
// std::ref(polMap),
// std::ref(cfs2_l),
// std::ref(spwidList),
// std::ref(spwRefFreqList),
// std::ref(nDataPol));
#include <images/Images/ImageInterface.h>
#include <synthesis/TransformMachines2/MakeCFArray.h>
#include <synthesis/TransformMachines2/ThreadCoordinator.h>
#include <casa/Arrays/ArrayMath.h>
#include <images/Images/PagedImage.h>
# include <hpg/hpg.hpp>

using namespace std;
using namespace casacore;

class ImagingEngine
{
public:
  typedef std::function<void(ThreadCoordinator& thcoord)> CFServerType ;
  // typedef std::function<void(ThreadCoordinator& thcoord// ,
  // 			     casa::refim::MakeCFArray& mkCF,
  // 			     bool& WBAwp, int& nW,
  // 			     casacore::ImageInterface<casacore::Float>& skyImage,
  // 			     casacore::Vector<Int>& polMap,
  // 			     casacore::CountedPtr<casa::refim::CFStore2>& cfs2_l,
  // 			     casacore::Vector<int>& spwidList,
  // 			     casacore::Vector<double>& spwRefFreqList,
  // 			     int& nDataPol
  // 			     )> CFServerType ;
  ImagingEngine():
    visResampler_p(NULL), cfc_p(NULL), cgrid_p(NULL), skyImage_p(NULL),
    weight_p(NULL), spwidList_p(NULL), spwRefFreqList_p(NULL),
    doPSF_p(false), normalize_p(false),isRoot_p(false),WBAwp_p(false),
    nW_p(1), imagingMode_p(),
    cfsi_g({1,false},{1,false},{1,true},{1,true}, 1)
  {};
  ~ImagingEngine() {};

private:

double run(CFServerType& CFSrvr,
	   CountedPtr<refim::VisibilityResamplerBase>& visResampler,
	   CountedPtr<refim::CFCache>& cfc,
	   PagedImage<Complex>& cgrid,
	   PagedImage<float>& skyImage,
	   Matrix<Float> weight,
	   const Vector<int>& spwidList,
	   Vector<double>& spwRefFreqList,
	   const bool& doPSF,
	   const bool& normalize,
	   const bool& isRoot,
	   const bool& WBAwp,
	   const int& nW,
	   const string& imagingMode)
  {
    // If no normalization is requested, AWProjectWBFT should not grid
    // for .weight image.
    //
    // This de-couples calculations for .weight, .psf, .residual, which
    // can now be done independently and in any order.
    //
    // The run for .residual image also save the sumwt image, since that
    // matches what production CASA does.  Which SoW out of .weight,
    // .psf, or .residual runs is the appropriate one is unresolved.
    // Probably all should be used, but this needs to be carefully
    // worked out.
    if (!normalize) ftm_g->setPBReady(true);
    
    if (imagingMode=="predict")  ftm_g->initializeToVis(cgrid,*vb_g);
    else                         ftm_g->initializeToSky(cgrid, weight, *vb_g);
    
    CountedPtr<casa::refim::CFStore2> cfs2_l;
    if (!cfc.null())
      {
	if (doPSF || (imagingMode=="weight"))
	  cfs2_l =  CountedPtr<casa::refim::CFStore2>(&cfc->memCacheWt2_p[0],false);//new CFStore2;
	else
	  cfs2_l = CountedPtr<casa::refim::CFStore2>(&(cfc->memCache2_p)[0],false);//new CFStore2;
      }
    
    Vector<int> chanMap, polMap;
    visResampler->getMaps(chanMap, polMap);
    //uint nDataPlanes = polMap.nelements();
    int nGridPlanes = skyImage.shape()[2]; 
    PolMapType mndx, conj_mndx;
    {
      auto ret = makeMNdx(std::string("stokesI.mndx"), polMap, nGridPlanes);
      mndx      = std::get<0>(ret);
      conj_mndx = std::get<1>(ret);
      
      auto prt =
	[](std::string tag, PolMapType& p) -> void
	{
	  cerr << tag << endl;
	  for( auto row : p)
	    {
	      for (auto col : row) cerr << col << " ";
	      cerr << endl;
	    }
	};
      prt(std::string("mndx:"),mndx);
      prt(std::string("cmndx:"),conj_mndx);
    }
    
    int nDataPol;
    // Extract SPW ref. frequency and the number of polarizations in the
    // data (nDataPol).
    {
      vi2_g->originChunks();
      vi2_g->origin();
      spwRefFreqList.assign(vb_g->subtableColumns().spectralWindow().refFrequency().getColumn());
      //log_l << " Ref. Freq.: " << spwRefFreqList << LogIO::POST;
      nDataPol  = vb_g->flagCube().shape()[0];
    }
    //
    // Finally, the data iteration loops.
    //-----------------------------------------------------------------------------------
    double griddingEngine_time=0;
    unsigned long vol=0;
    ProgressMeter pm(1.0, vi2_g->ms().nrow(),
		     "Gridding", "","","",true);
    DataIterator di(isRoot);
    
    if (ftm_g->name() != "AWProjectWBFTHPG")
      {
	// auto waitForCFReady = [](int&, int&){}; // NoOp
	// auto notifyCFSent   = [](const int&){}; //NoOp
	auto ret = di.dataIter(vi2_g, vb_g, ftm_g,doPSF,imagingMode);
	griddingEngine_time += std::get<2>(ret);
	vol+= std::get<1>(ret);
      }
    else // if (ftm_g->name()=="AWProjectWBFTHPG")
      {
	casa::refim::MakeCFArray mkCF(mndx,conj_mndx);
	ThreadCoordinator thcoord;
	thcoord.newCF=false;
	
	// Start the CFServer thread.
	auto cfPrep = std::async(&CFSrvr,
				 std::ref(thcoord)// ,
				 // std::ref(mkCF),
				 // std::ref(WBAwp),
				 // std::ref(nW),
				 // std::ref(skyImage),
				 // std::ref(polMap),
				 // std::ref(cfs2_l),
				 // std::ref(spwidList),
				 // std::ref(spwRefFreqList),
				 // std::ref(nDataPol)
				 );
	
	// First set of CFs have to be ready before proceeding. The
	// ThreadCoordinator state after this remains CFReady=true,
	// since the call to .waitForCFReady_or_EoD() in the
	// DataIterator should immediately return.  The CFReady state is
	// reset in the lambda function code passed to the DataIterator
	// for thread coordination.
	thcoord.waitForCFReady_or_EoD();
	
	//-------------------------------------------------------------------------------------------
	// Lambda functions with the code to coordinate the two threads
	// via the data iteration loops in the DataIterator object.  The
	// following functions assume that the MS iteraters over the SPW
	// axis.
	//
	// If the VB has a new SPW ID, increment the index into the list
	// of the selected SPW IDs, and wait for CFReady signal from the
	// CFServer thread. Once that is received, send the current CFSI
	// and DeviceCFArray to the visResampler. This function is used
	// in the chunk iterations of VI2.  When this returns,
	// VisResampler is ready for gridding, which is then triggered.
	// That in-turn first sends the current DeviceCFArray to the
	// device and issues the CFSent signal via a call to the
	// notifyCFSent() function.  This unblocks the CFServe thread,
	// which proceeds to load the next CF set.
	//
	auto waitForCFReady =
	  [this, &thcoord, &spwidList, &visResampler](int& nVB, int& spwNdx)
	  {
	    if (vb_g->spectralWindows()(0) != spwidList[spwNdx])
	      {
		nVB=0;    // Reset the VB count for the new SPW
		spwNdx++; // Advance the SPW ID counter
		//
		// At this point the internal state of the
		// ThreadCoordinator object remains CFReady=True from an
		// earlier call to thcoord.waitForCFReady_or_EoD(), soon
		// after starting the CFServer thread
		// (std::async(&CFServer,...).  This earlier call is to
		// make sure that the code does not proceed to using the
		// data iterators till the first CFs are loaded and
		// ready for use in the memory.
		//
		// .setCFReady(false) explicitly sets the internal state
		// of the ThreadCoordinator object to CFReady=false.
		//
		thcoord.waitForCFReady_or_EoD(); // Wait for notification from the CFServer
		thcoord.setCFReady(false);
	      }
	    if (thcoord.newCF)
	      {
		visResampler->setCFSI(cfsi_g);
		
		if (visResampler->set_cf(dcfa_sptr_g)==false)
		  throw(AipsError("Device CFArray pointer is null in CFServer"));
	      }
	  };
	//-------------------------------------------------------------------------------------------
	auto notifyCFSent =
	  [this,&thcoord](const int& nVB)
	  {
	    //cerr << "notifyCFSent: nVB=" << nVB << " !thcoord.isEod()="<<!thcoord.isEoD() << endl;
	    if ((nVB==0) && (!thcoord.isEoD()))
	      {
		cerr << "gridderEngine: CFSent notification" << endl;
		thcoord.setCFSent(true);
		thcoord.newCF=false;
		thcoord.Notify_CFSent();
		dcfa_sptr_g.reset();	  
	      }
	  };
	//-------------------------------------------------------------------------------------------
	
	auto ret = di.dataIter(vi2_g, vb_g, ftm_g,doPSF,imagingMode,
			       waitForCFReady, notifyCFSent);
	
	griddingEngine_time += std::get<2>(ret);
	vol+= std::get<1>(ret);
	
	cfPrep.wait();
      }
    return griddingEngine_time;
    // End of data iteration loops
    //-----------------------------------------------------------------------------------
  };



  CFServerType CFSrvr_p;

  CountedPtr<refim::VisibilityResamplerBase>* visResampler_p;
  CountedPtr<refim::CFCache>* cfc_p;
  PagedImage<Complex>* cgrid_p;
  PagedImage<float>* skyImage_p;
  Matrix<Float>* weight_p;
  Vector<int>* spwidList_p;
  Vector<double>* spwRefFreqList_p;

  bool doPSF_p;
  bool normalize_p;
  bool isRoot_p;
  bool WBAwp_p;
  int nW_p;
  string imagingMode_p;

  vi::VisBuffer2 *vb_g;
  vi::VisibilityIterator2 *vi2_g;
  CountedPtr<refim::FTMachine> ftm_g;
  hpg::CFSimpleIndexer cfsi_g;
  std::shared_ptr<hpg::RWDeviceCFArray> dcfa_sptr_g;
};

