
casacore::String oCalTable;
CalAnalysis* poCA;

std::string uint2string( const unsigned int &number );

bool parseInput( const ::casac::variant& field, const ::casac::variant& antenna,
    const ::casac::variant& timerange, const ::casac::variant& spw,
    const ::casac::variant& feed, const std::string& axis,
    const std::string& ap, const bool& norm, const bool& unwrap,
    const double& jumpmax, CalAnalysis::INPUT& oInput );

bool parseField( const ::casac::variant& field, casacore::Vector<unsigned int>& oField );

bool parseAntenna( const ::casac::variant& antenna, casacore::Vector<unsigned int>& oAntenna1,
    casacore::Vector<int>& oAntenna2 );

bool parseTimeRange( const ::casac::variant& timerange, double& dStartTime,
    double& dStopTime, casacore::Vector<double>& oTime );

bool parseSPW( const ::casac::variant& spw, casacore::Vector<unsigned int>& oSPW,
    casacore::Vector<casacore::Vector<unsigned int> >& oChannel );

bool parseFeed( const ::casac::variant& feed, casacore::Vector<casacore::String>& oFeed );

bool parseAxis( const std::string& axis, CalStats::AXIS& eAxisIterUserID );

bool parseRAP( const std::string& ap, CalAnalysis::RAP& eRAP );

bool parseJumpMax( const double& jumpmax, double& dJumpMax );

bool parseArg( const std::string& order, const std::string& type,
    const bool& weight, CalStats::ARG<CalStatsFitter::FIT>& oArg );

bool parseOrder( const std::string& order, CalStatsFitter::ORDER& eOrder );

bool parseType( const std::string& type, CalStatsFitter::TYPE& eType );

bool parseWeight( const bool& weight, CalStatsFitter::WEIGHT& eWeight );

template <typename T>
bool writeInput( const CalAnalysis::OUTPUT<T>& oOutput, const unsigned int& row,
    const unsigned int& col, ::casac::record& oRecIter );

template <typename T>
bool writeData( const CalAnalysis::OUTPUT<T>& oOutput, const unsigned int& row,
    const unsigned int& col, ::casac::record& oRecIter );

template <typename T>
bool writeFit( const CalStats::ARG<T>& oArg,
    const CalAnalysis::OUTPUT<T>& oOutput, const unsigned int& row, const unsigned int& col,
    ::casac::record& oRecIter );
