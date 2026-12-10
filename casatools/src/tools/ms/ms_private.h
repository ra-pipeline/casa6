bool detached(bool verbose=true);
bool ready2write_();
bool doMSSelection(const ::casac::record& exprs, 
	const bool onlyparse=false);
void setNewSel(const casacore::MeasurementSet& newSelectedMS);

bool checkinit();
casacore::Vector<int> getCorrTypes(casa::vi::VisBuffer2* vb2);
casacore::Vector<int> getCorrTypes(casacore::MSColumns& msc);
casacore::Vector<int> getspectralwindows();
casacore::Vector<int> getifrnumbers();
casacore::Vector<int> getbaselines(casa::vi::VisBuffer2* vb2);

casacore::Vector<int> addgaps(
        casacore::Vector<int> ifrnums, int gap);
void convertPoln(casacore::Cube<casacore::Complex>& inputcube, 
        casa::vi::VisBuffer2* vb);
void completeMissingIfrs(casacore::Vector<int>& inputvec, 
        casacore::Record& rec, casacore::String field);
casacore::Array<int> getFlagCount(
        casacore::Array<bool> flagcube, bool ifraxis);
casacore::String getSpwExpr();

// for getdata2 axis_info:
casacore::Vector<casacore::String> getCorrAxis(casa::vi::VisBuffer2* vb2);
casacore::Vector<casacore::String> getCorrAxis(casacore::MSColumns& msc);
void getWantedPolNames(casacore::Vector<casacore::String>& names);
casacore::Record getFreqAxis();
casacore::Record getIfrAxis();
void addTimeAxis(casacore::Record& rec);
void incTimeAxis(casacore::IPosition& cubeshape);

// Add data to return record (getdata), with helpers:
bool getitem(casacore::String item, casa::vi::VisBuffer2* vb2,
        casacore::Record& addToRec, bool ifraxis);
bool getitem(casacore::String item, casacore::MSColumns& msc,
        casacore::Record& outputRec);
void addAvgFlagWeightToRecord(const casacore::Array<bool>& avgflag,
    const casacore::Array<float>& avgweight,
    casacore::Record& outputRec);
bool itemIsData(casacore::String item);
casacore::String getbaseitem(casacore::String item);
template <typename T> void getIfrArray(casacore::Array<T>& inputarray, 
        casa::vi::VisBuffer2* vb2);
void getInfoOptions(casacore::Vector<bool> info_options, 
        casacore::Record& rec);
template <typename T> void addArrayToRec(casacore::Array<T>& inputarray, 
        casacore::Record& rec, casacore::String field,
        bool ifraxis=false);
template <typename T> void addVectorToRec(casacore::Vector<T>& inputvec,
        casacore::Record& rec, casacore::String field);
// If averaging requested
void getAveragedValues(casacore::Vector<casacore::String> fieldnames, 
        casacore::Record& rec);
void getAvgSigma(casacore::Array<float>& sigma);

// for putdata2
bool allowPut(casacore::String fieldname);
void putitem(unsigned int fieldId, casa::vi::VisBuffer2* vb2,
        casacore::Record& inputRecord, int startrow,
        int subchunk);
template <typename T> void ifrToArray(casacore::Array<T>& ifrarray,
        casa::vi::VisBuffer2* vb2);


casacore::MeasurementSet *itsMS, *itsOriginalMS, *itsSelectedMS;
casacore::MSSelector *itsSel;
casacore::LogIO *itsLog;
casacore::MSSelection *itsMSS;
casa::VisibilityIterator *itsVI;
casa::vi::VisibilityIterator2 *itsVI2;

bool doingIterations_p;
bool doingAveraging_p;
bool initSel_p;
bool maxrows_p;
int nAnt1_p;
casacore::String polnExpr_p;
casacore::String chanselExpr_p;
casacore::Vector<int> wantedpol_p;
casacore::Vector<int> ifrnumbers_p;
std::vector<long> chansel_p; // nchan, start, width, inc

void addephemcol(const casacore::MeasurementSet& appendedMS);
