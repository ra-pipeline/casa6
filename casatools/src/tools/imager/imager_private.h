
casacore::MeasurementSet *itsMS;
bool hasValidMS_p;
casa::Imager *itsImager;
std::unique_ptr<casacore::LogIO> itsLog;

bool mrvFromString(casacore::MRadialVelocity &,  const std::string &);
bool mdFromString(casacore::MDirection &,  const std::string &);
     bool mpFromString(casacore::MPosition &,  const std::string &);

