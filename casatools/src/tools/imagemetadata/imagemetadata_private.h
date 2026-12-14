private:

std::unique_ptr<casacore::LogIO> _log;

std::shared_ptr<casa::ImageMetaDataRW<float> > _mdf;
std::shared_ptr<casa::ImageMetaDataRW<casacore::Complex> > _mdc;

static const std::string _class;

void _exceptIfDetached() const;

