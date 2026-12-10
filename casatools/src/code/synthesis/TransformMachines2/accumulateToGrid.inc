// -*- C++ -*-
//
// File to include to get the inner gridding loops without a function call
//
//--------------------------------------------------------------------------------
  {
    int iLoc[2];
    bool Dummy;
    Complex wt;

    Vector<int> iCFPos(4,0);
    const int * __restrict__ gridInc_p_ptr= gridInc_p.getStorage(Dummy);
    const int * __restrict__ iGrdPosPtr = igrdpos.getStorage(Dummy);
    T* __restrict__ gridStore = grid.getStorage(Dummy);

    const int* scaledSupport_ptr=support.getStorage(Dummy);
    const float *scaledSampling_ptr=sampling.getStorage(Dummy);
    const double *off_ptr=off.getStorage(Dummy);
    const int *loc_ptr = loc.getStorage(Dummy);
    int *iCFPos_ptr = iCFPos.getStorage(Dummy);
    const int* convOrigin_ptr=convOrigin.getStorage(Dummy);
    int *igrdpos_ptr=igrdpos.getStorage(Dummy);
    int *cfInc_p_ptr = cfInc_p.getStorage(Dummy);
    
    int phaseGradOrigin_l[2];
    phaseGradOrigin_l[0] = cached_phaseGrad_p.shape()(0)/2;
    phaseGradOrigin_l[1] = cached_phaseGrad_p.shape()(0)/2;
   

    for(int iy=-scaledSupport_ptr[1]; iy <= scaledSupport_ptr[1]; iy++) 
      {
	//	iloc_ptr[1]=SynthesisUtils::nint((scaledSampling_ptr[1]*iy+off_ptr[1])-1);
	iLoc[1]=(int)((scaledSampling_ptr[1]*iy+off_ptr[1]));
	igrdpos_ptr[1]=loc_ptr[1]+iy;
        iCFPos_ptr[1] =iLoc[1]+convOrigin_ptr[1];

	for(int ix=-scaledSupport_ptr[0]; ix <= scaledSupport_ptr[0]; ix++) 
	  {
	    //	    iloc_ptr[0]=SynthesisUtils::nint((scaledSampling_ptr[0]*ix+off_ptr[0])-1);
	    iLoc[0]=(int)((scaledSampling_ptr[0]*ix+off_ptr[0]));
	    igrdpos_ptr[0]=loc_ptr[0]+ix;
	    iCFPos_ptr[0] =iLoc[0]+convOrigin_ptr[0];
	    wt = getFrom4DArray((const Complex * __restrict__ &)convFuncV, 
				iCFPos_ptr,cfInc_p_ptr);//cfArea;
	    if (dataWVal > 0.0) {wt = conj(wt);}
	    norm += (wt);
	    if (finitePointingOffsets)
	      {
		wt *= cached_phaseGrad_p(iLoc[0]+phaseGradOrigin_l[0],
					 iLoc[1]+phaseGradOrigin_l[1]);
	      }
	    addTo4DArray_ptr(gridStore,iGrdPosPtr,gridInc_p_ptr, nvalue,wt);
	  }
      }
  }
