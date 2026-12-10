#if ! defined (ViColumns_H_121126_1506)
#define ViColumns_H_121126_1506

#include <casacore/casa/aips.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>


namespace casa {

namespace vi {

class ViColumns2 {

public:

    ViColumns2 ();

    void attachColumns (const casacore::Table & t, bool attachSpecialColumns = true);


    casacore::ScalarColumn<int>    antenna1_p;
    casacore::ScalarColumn<int>    antenna2_p;
    casacore::ScalarColumn<int>    array_p;
    casacore::ArrayColumn<casacore::Complex> corrVis_p;
    casacore::ScalarColumn<int>    dataDescription_p;
    casacore::ScalarColumn<double> exposure_p;
    casacore::ScalarColumn<int>    feed1_p;
    casacore::ScalarColumn<int>    feed2_p;
    casacore::ScalarColumn<int>    field_p;
    casacore::ArrayColumn<bool>    flagCategory_p;
    casacore::ScalarColumn<bool>   flagRow_p;
    casacore::ArrayColumn<bool>    flag_p;
    casacore::ArrayColumn<float>   floatVis_p;
    casacore::ArrayColumn<casacore::Complex> modelVis_p;
    casacore::ScalarColumn<int>    observation_p;
    casacore::ScalarColumn<int>    processor_p;
    casacore::ScalarColumn<int>    scan_p;
    casacore::ArrayColumn<float>   sigma_p;
    casacore::ScalarColumn<int>    state_p;
    casacore::ScalarColumn<double> timeCentroid_p;
    casacore::ScalarColumn<double> timeInterval_p;
    casacore::ScalarColumn<double> time_p;
    casacore::ArrayColumn<double>  uvw_p;
    casacore::ArrayColumn<casacore::Complex> vis_p;
    casacore::ArrayColumn<float>   weightSpectrum_p;
    casacore::ArrayColumn<float>   sigmaSpectrum_p;
    casacore::ArrayColumn<float>   weight_p;

    bool isFloatDataPresent () const;

private:

    bool floatDataFound_p;

};

} // namespace vi

} // end namespace casa

#endif // ! defined (ViColumns_H_121126_1506)
