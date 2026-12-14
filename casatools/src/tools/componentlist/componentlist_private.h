// Private members and functions
//
casacore::LogIO         *itsLog;
casa::ComponentList *itsList;
casa::ComponentList *itsBin;

vector<int> _checkIndices(int which,
                                     const std::string& function,
                                     const std::string& message) const;

vector<int> _checkIndices(const vector<int>& which,
                                     const std::string& function,
                                     const std::string& message) const;

void _checkIndex(int which) const;

int _checkFluxPol(const std::string &polString);
