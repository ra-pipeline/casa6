  //
  //-------------------------------------------------------------------------
  //  
  void makeAWLists(CFBuffer& cfb, const bool& wbAWP, const int& nw,
		   const double& imRefFreq, const double& spwRefFreq,
		   Vector<Int>& wNdxList, Vector<Int>& spwNdxList,
		   const int vbSPW)
  {
    Vector<Double> wVals, fVals; PolMapType mVals, mNdx, conjMVals, conjMNdx;
    Double fIncr, wIncr;

    //
    // The following can be generalized to pick a subset of CFs along
    // W and SPW axis in the CFB.  Perhaps also useful in the longer
    // run, e.g. when using a super-set CFC not all of which may be
    // used for a given imaging.
    //
    cfb.getCoordList(fVals,wVals,mNdx, mVals, conjMNdx, conjMVals, fIncr, wIncr);

    // W-pixels in the CFC should be >= w-planes user setting
    assert(wVals.nelements() >= nw);

    // Make list of W-CF indexes
    int nWCFs=(nw<=1)?nw:wVals.nelements();
    wNdxList.resize(nWCFs);
    for(int i=0;i<nWCFs;i++) wNdxList[i] = i;

    // Make list of SPW-CF indexes
    int nSPWCFs=fVals.nelements();
    if (wbAWP==true)
      {
	// If a valid SPW ID is given, translate it to the spwNdx for the nearest SPW
	if ((vbSPW>=0))// && (vbSPW <nSPWCFs))
	  {
	    int refSPW;
	    std::vector<double> stdList(nSPWCFs);
	    for (int i=0; i<nSPWCFs; i++) stdList[i] = fVals[i];
	    Double refCFFreq = SynthesisUtils::stdNearestValue(stdList, spwRefFreq, refSPW);

	    spwNdxList.resize(1);
	    spwNdxList[0]=refSPW;
	  }
	else
	  {
	    spwNdxList.resize(nSPWCFs);
	    for(int i=0;i<nSPWCFs;i++) spwNdxList[i] = i;
	  }
      }
    else
      {
	// For wbAWP=F, pick up the CF closest to the image reference frequency
	int refSPW;
	std::vector<double> stdList(nSPWCFs);
	for (int i=0; i<nSPWCFs; i++) stdList[i] = fVals[i];
	Double refCFFreq = SynthesisUtils::stdNearestValue(stdList, imRefFreq, refSPW);

	spwNdxList.resize(1);
	spwNdxList[0]=refSPW;
      }

    return;
  }
