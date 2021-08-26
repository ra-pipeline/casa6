int getNearestSpw(const Vector<Double>& fList, const Double& freq)
{
  int n = fList.nelements();
  std::vector<double> stdList(n);
  for (int i=0; i<n; i++)
    stdList[i] = fList[i];
  int refSpw;
  Double ref = SynthesisUtils::stdNearestValue(stdList, freq, refSpw);
  return refSpw;
  
}
// int getNearestSpw(const VisBuffer2& vb, const Double& freq)
// {
//   // const Vector<Double> fList(vb.subtableColumns().spectralWindow().refFrequency().get());
//   // return getNearestSpw(fList, freq);

//   // int nSpw=vb.subtableColumns().spectralWindow().nrow();
//   // std::vector<double> spwRefFreq(nSpw);
//   // for (int i=0; i<nSpw; i++)
//   //   spwRefFreq[i] = vb.subtableColumns().spectralWindow().refFrequency()(i);
//   // int refSpw;
//   // Double ref = SynthesisUtils::stdNearestValue(spwRefFreq, freq, refSpw);
//   // return refSwp;
// }
  //
  //-----------------------------------------------------------------------------------
  // Page-in the required CFs and load them on the device.
  //
  hpg::CFSimpleIndexer AWVisResamplerHPG::loadCF(VBStore& vbs, Int& nGridPol, Int& nDataPol, bool send_to_device)
  {
    LogIO log_l(LogOrigin("HPGLoadCF","loadCF"));


    Int wProjPlanes=1; // No W-projection for now.

    Int vbSpw = (vbs.vb_p)->spectralWindows()(0);
    // if (cachedVBSpw_p != vbSpw)
    //   cachedVBSpw_p=vbSpw;

    Bool Dummy;
    Int irow=0,ichan=0, nWCF=1, nFreqCF, nPolCF, wndx=0,cfFreqNdx=0;
    Vector<float> sampling(2);
    Vector<Int> support(2), cfShape;
    Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
    Double vbPA = vbs.paQuant_p.getValue("rad"),
      *freq=vbs.freq_p.getStorage(Dummy),
      cfRefFreq,dataWVal,fIncr, wIncr;
    Float s;
    CountedPtr<CFBuffer> cfb = (*vb2CFBMap_p)[irow];
    cfb->getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);

    if (wProjPlanes > 1) nWCF = wVals.nelements();
    nFreqCF = fVals.nelements();

    //    std::vector<double> tt=fVals;
    int refSpw = getNearestSpw(fVals,vbs.imRefFreq_p);
    cerr << "W, F, RefFreq: "
	 << refSpw << " " << wVals.nelements() << " " << fVals.nelements() << " " << vbs.imRefFreq_p
	 << endl;


    // Always load all W-CFs for one SPW-CF given by cfFreqNdx
    //nFreqCF = 1;

    
    dataWVal = vbs.vb_p->uvw()(2,irow);
    if (wProjPlanes > 1) wndx = cfb->nearestWNdx(abs(dataWVal)*freq[ichan]/C::c);
    cfFreqNdx = cfb->nearestFreqNdx(vbSpw,ichan,false);//vbs.conjBeams_p);

    //cfFreqNdx=0;
    
    //    cerr << "wndx, cfFreqNdx, vbSpw: " << wndx << " " << cfFreqNdx << " " << vbSpw << endl;

    // Load all SPW-CFs for a given W  // For A-Only
    unsigned nCF; // SB: =nFreq;
    // Load all W-CFs for a given SPW // For W-only
    //    unsigned nCF=nW;

    cfb->getParams(cfRefFreq, s, support(0), support(1),cfFreqNdx,wndx,0);
    sampling(0) = sampling(1) = SynthesisUtils::nint(s);

    nPolCF=0;
    std::map<int,int> p2m; // MP: map of mNdx[][] value to mueller index for CFArray
    if (cfArray.oversampling()==0)
      {
	uInt nChan=1;
	unsigned nc=mNdx[0].shape()(0),nr=mNdx.shape()(0);
	for (int r=0;r<nr;r++)
	  {
            // MP: the use of "p2m" fixes the issue mentioned below
            for (int c=0;c<mNdx[r].shape()[0];c++) {
              auto p = mNdx[r][c];
              if (p >= 0 && p2m.count(p) == 0) {
                auto m = p2m.size();
                p2m[p] = m;
              }
            }
	    // This assumes that all entries are unique elements of
	    // the Mueller matrix.  In effect, this ignores symmetries
	    // in the Mueller matrix elements, which can (should?) be
	    // exploited to reduce memory footprint.
	    // SB: nPolCF += conjMNdx[r].shape()(0); 
	    cerr  << mNdx[r] << endl;
	  }
        nPolCF = p2m.size();
	log_l << "CFBuffer shape (nW x nF x nPol): " << nWCF << " x " << nFreqCF << " x " << nPolCF << LogIO::POST;

        nCF = nWCF * nFreqCF;// * nPolCF; // MP: Sanjay, this doesn't seem correct in all contexts it's used in
	log_l << "Setting cfArray size: " << "nCF: " << nCF << " x " << nPolCF << " sampling: " << sampling(0) << LogIO::POST;
	


	cfArray.setSize((unsigned)(nCF),(unsigned)sampling(0));
      }
		      
    // This is for the W-axis for A-only and for the Freq-axis for
    // W-Only This allows us to pick all SPW-CFs for a single W (w=),
    // or all W-CFs for a single SPW
    int dummyNdx=cfFreqNdx; 
    dummyNdx=0;
    // CFSimpleIndexer(
    //   const axis_desc_t& baseline_class,
    //   const axis_desc_t& time,
    //   const axis_desc_t& w_plane,
    //   const axis_desc_t& frequency,
    //   unsigned mueller)

    hpg::CFSimpleIndexer cfsi({1,false},{1,false},{nWCF,true},{nFreqCF,true}, nPolCF);
    for (int iCF=0;iCF<(int)nCF;iCF++) // MP: Sanjay, should this differentiate between W and freq iteration?
      {
	// Loop over all image-plane polarization planes.
	for(Int ipol=0; ipol< nDataPol; ipol++) 
	  { 
	    {  
	      Int targetIMPol=polMap_p(ipol);
	      if ((targetIMPol>=0) && (targetIMPol<nGridPol)) 
		{
		  Vector<int> mRow = mNdx[ipol];
		  // ipol determines the targetIMPol.  Each targetIMPol gets a row of CFs (mRow).
		  // visVecElements is gridded using the convFuncV and added to the target grid.
				  
		  for (uInt mCols=0;mCols<mRow.nelements(); mCols++) 
		    {
		      //int visVecElement=mCols;
		      int muellerElement;
		      Complex* convFuncV=NULL;
		      if (hpgCFInit==0)
			{
			  convFuncV=getConvFunc_p(vbPA,cfShape, support,muellerElement,
						  cfb, dataWVal,
						  //cfFreqNdx, iCF,
						  //dummyNdx, iCF,    //For W-Only  fndx=dummyNdx=0, wndx=iCF
						  iCF, dummyNdx, //for A-Only  fndx=iCF,        wndx=dummyNdx=0
						  mNdx, conjMNdx, ipol,  mCols);
			  //visVecElement=(int)(muellerElement%nDataPol);

			  // SB: hpg::CFCellIndex cfCellNdx(0,0,0,iCF,mNdx[ipol][mCols],mCols);

			  // Reference:
			  // CFCellIndex(unsigned baseline_class,  unsigned time, unsigned w_plane, unsigned frequency, unsigned mueller)

                          // MP: Sanjay, the 3rd and 4th indexes aren't right -- related to comment above on iCF loop
                          // we need to differentiate between W and freq indexes
			  //hpg::CFCellIndex cfCellNdx(0,0,dummyNdx,iCF,mNdx[ipol][mCols]); // MP: last arg changed from mNdx[ipol][mCols]
			  //hpg::CFCellIndex cfCellNdx(0,0,dummyNdx,iCF,p2m.at(mNdx[ipol][mCols])); // MP: last arg changed from mNdx[ipol][mCols]

			  //                                 (BL, PA, W, Freq, Pol)
			  hpg::CFCellIndex cfCellNdx(0,0,dummyNdx,iCF,(mNdx[ipol][mCols])); // MP: last arg changed from mNdx[ipol][mCols]
                                                                                                  // SB: Check if p2m.at(mNdx[ipol][mCols] should go to mNdx[ipol][mCols]
			  // tt[0] ==> pol
			  // tt[1] ==> cube : should always be 0
			  // tt[2] ==> group : linearized index from (BLType, PA, W, SPW)
			  std::array<unsigned, 3> tt=cfsi.cf_index(cfCellNdx);
			  // cerr << "NDX: " << dummyNdx << " iCF: " << iCF << " mNdx[ipol][mCols]: " << mNdx[ipol][mCols]
			  //      << " ipol: " << ipol << " mCols: " << mCols << " targetIMPol: " << targetIMPol << endl
			  //   //                               << "m: " << p2m.at(mNdx[ipol][mCols]) << endl // MP
			  //      << "tt: " << tt[0] << " " << tt[1] <<  " " << tt[2] << endl;

			  // cerr << "(CF: " << iCF << ", Sup: " << support(0) <<") tt:" << tt[0] << " " << tt[1] << " " << tt[2] << endl;

			  cfArray.resize(iCF,cfShape(0), cfShape(1));//This allocates internal buffers in CFArray.
			  // SB: cfArray.setValues(convFuncV, iCF, cfShape(0), cfShape(1), mNdx[ipol][mCols], 0); 

                          // MP: Sanjay, something along these lines is required, but we need to sort out the iCF issue first
                          // cfArray.setValues(convFuncV, tt[2], cfShape(0), cfShape(1), tt[0], tt[2]);
			  cfArray.setValues(convFuncV, iCF, cfShape(0), cfShape(1), tt[0], tt[1]); // MP

			  //cerr << "Extents: " << cfArray.extents(iCF)[0] << " " << cfArray.extents(iCF)[1] << endl;
			}
		    }
		}
	    }
	  } // End poln-loop
	//	cerr << "CFArray.extents: " << cfArray.extents(iCF)[0] << " " << cfArray.extents(iCF)[1] << " " << cfArray.extents(iCF)[2] << " " << cfArray.extents(iCF)[3] << endl;
	//	cerr << endl;
      } //iw
    if (send_to_device)
      {
	// log_l << "Sending CFs..." << LogIO::POST;
	hpg::opt_t<hpg::Error> err=
	  hpgGridder_p->set_convolution_function(hpg::Device::OpenMP, std::move(cfArray));
	if (err)
	  {
	    log_l << "HPGError: "  //<< err->message();
		  << " " << static_cast<int>(err->type()) << LogIO::WARN;
	  }
	hpgCFInit=2;
	// log_l << "...done (sending CFs)." << LogIO::POST;

	//cerr << endl;
      }
    return cfsi;
  }
