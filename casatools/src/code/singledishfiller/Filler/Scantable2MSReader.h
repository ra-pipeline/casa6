/*
 * ScantableReader.h
 *
 *  Created on: Jan 5, 2016
 *      Author: nakazato
 */

#ifndef SINGLEDISH_FILLER_SCANTABLE2MSREADER_H_
#define SINGLEDISH_FILLER_SCANTABLE2MSREADER_H_

#include <string>
#include <memory>
#include <functional>

// casacore includes
#include <casacore/casa/Containers/Record.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <singledishfiller/Filler/ReaderInterface.h>
#include <singledishfiller/Filler/ScantableIterator.h>

namespace casa { //# NAMESPACE CASA - BEGIN

class Scantable2MSReader final : public ReaderInterface {
public:
  // do nothing implementation for OptionalTables
  using OptionalTables = NullOptionalTables<Scantable2MSReader>;

  Scantable2MSReader(std::string const &scantable_name);
  virtual ~Scantable2MSReader();

  // get number of rows for MAIN table
  size_t getNumberOfRows() const override {
    if (!main_table_) {
      return 0;
    }
    return main_table_->nrow();
  }

  bool isFloatData() const override {
    bool is_float = true;
    if (!main_table_) {
      is_float = false;
    } else {
      casacore::String pol_type = main_table_->keywordSet().asString("POLTYPE");
      casacore::ScalarColumn<unsigned int> polno_column(*main_table_, "POLNO");
      unsigned int max_pol = max(polno_column.getColumn());
//      std::cout << "pol_type=" << pol_type << " max_pol=" << max_pol << std::endl;
      if ((max_pol == 3) && (pol_type == "linear" || pol_type == "circular")) {
        is_float = false;
      }
    }
//    std::cout << "is_float = " << is_float << std::endl;
    return is_float;
  }

  casacore::MDirection::Types getDirectionFrame() const override {
    return casacore::MDirection::J2000;
  }

  casacore::String getDataUnit() const override {
	  return main_table_->keywordSet().asString("FluxUnit");
  }

  // to get OBSERVATION table
  bool getObservationRow(sdfiller::ObservationRecord &record) override {
    POST_START;

    bool return_value = get_observation_row_(record);

    POST_END;
    return return_value;
  }

  // to get ANTENNA table
  bool getAntennaRow(sdfiller::AntennaRecord &record) override {
    POST_START;

    bool return_value = get_antenna_row_(record);

    POST_END;
    return return_value;
  }

  // to get PROCESSOR table
  bool getProcessorRow(sdfiller::ProcessorRecord &record) override {
    POST_START;

    bool return_value = get_processor_row_(record);

    POST_END;
    return return_value;
  }

  // to get SOURCE table
  bool getSourceRow(sdfiller::SourceRecord &record) override {
    POST_START;

    bool return_value = get_source_row_(record);

    POST_END;
    return return_value;
  }

  // to get FIELD table
  bool getFieldRow(sdfiller::FieldRecord &record) override {
    POST_START;

    bool return_value = get_field_row_(record);

    POST_END;
    return return_value;
  }

  // to get SOURCE table
  bool getSpectralWindowRow(sdfiller::SpectralWindowRecord &record) override {
    POST_START;

    bool return_value = get_spw_row_(record);

    POST_END;
    return return_value;
  }

  // for DataAccumulator
  bool getData(size_t irow, sdfiller::DataRecord &record) override ;

protected:
  void initializeSpecific() override ;
  void finalizeSpecific() override ;

private:
  std::unique_ptr<casacore::Table> main_table_;
  casacore::Table tcal_table_;
  casacore::Table weather_table_;

  casacore::ScalarColumn<unsigned int> scan_column_;
  casacore::ScalarColumn<unsigned int> cycle_column_;
  casacore::ScalarColumn<unsigned int> ifno_column_;
  casacore::ScalarColumn<unsigned int> polno_column_;
  casacore::ScalarColumn<unsigned int> beam_column_;
  casacore::ScalarColumn<unsigned int> flagrow_column_;
  casacore::ScalarColumn<double> time_column_;
  casacore::ScalarColumn<double> interval_column_;
  casacore::ScalarColumn<int> srctype_column_;
  casacore::ArrayColumn<float> data_column_;
  casacore::ArrayColumn<unsigned char> flag_column_;
  casacore::ArrayColumn<double> direction_column_;
  casacore::ArrayColumn<double> scanrate_column_;
  casacore::ScalarColumn<casacore::String> fieldname_column_;
  casacore::ArrayColumn<float> tsys_column_;
  casacore::ScalarColumn<unsigned int> tcal_id_column_;
  casacore::ScalarColumn<unsigned int> weather_id_column_;
  casacore::ArrayColumn<float> tcal_column_;
  casacore::ScalarColumn<float> temperature_column_;
  casacore::ScalarColumn<float> pressure_column_;
  casacore::ScalarColumn<float> humidity_column_;
  casacore::ScalarColumn<float> wind_speed_column_;
  casacore::ScalarColumn<float> wind_direction_column_;
  casacore::Vector<unsigned int> sorted_rows_;
  ScantableFieldIterator::Product field_map_;
  ScantableFrequenciesIterator::Product num_chan_map_;
  std::map<unsigned int, unsigned int> tcal_id_map_;
  std::map<unsigned int, unsigned int> weather_id_map_;
  casacore::String pol_type_;

  std::function<bool(sdfiller::AntennaRecord &)> get_antenna_row_;
  std::function<bool(sdfiller::FieldRecord &)> get_field_row_;
  std::function<bool(sdfiller::ObservationRecord &)> get_observation_row_;
  std::function<bool(sdfiller::ProcessorRecord &)> get_processor_row_;
  std::function<bool(sdfiller::SourceRecord &)> get_source_row_;
  std::function<bool(sdfiller::SpectralWindowRecord &)> get_spw_row_;

  std::unique_ptr<ScantableFieldIterator> field_iter_;
  std::unique_ptr<ScantableFrequenciesIterator> freq_iter_;
  std::unique_ptr<ScantableSourceIterator> source_iter_;

  bool getAntennaRowImpl(sdfiller::AntennaRecord &record);
  bool getFieldRowImpl(sdfiller::FieldRecord &record);
  bool getObservationRowImpl(sdfiller::ObservationRecord &record);
  bool getProcessorRowImpl(sdfiller::ProcessorRecord &record);
  bool getSourceRowImpl(sdfiller::SourceRecord &record);
  bool getSpectralWindowRowImpl(sdfiller::SpectralWindowRecord &record);

  template<class _Record>
  bool noMoreRowImpl(_Record &) {
    POST_START;POST_END;
    return false;
  }

  template<class _Iterator, class _Record, class _Func>
  bool getRowImplTemplate(std::unique_ptr<_Iterator> &iter, _Record &record,
      _Func &func, typename _Iterator::Product *product = nullptr) {
    POST_START;

    if (!iter) {
      iter.reset(new _Iterator(*main_table_));
    }

    bool more_data = iter->moreData();
    if (more_data) {
      iter->getEntry(record);
      iter->next();
    } else {
      // seems to be passed through all the table, deallocate iterator
      iter->getProduct(product);
      iter.reset(nullptr);
      // and then redirect function pointer to noMoreRowImpl
      func = [&](_Record &r) {return Scantable2MSReader::noMoreRowImpl<_Record>(r);};
    }

    POST_END;

    return more_data;
  }
};

} //# NAMESPACE CASA - END

#endif /* SINGLEDISH_FILLER_SCANTABLE2MSREADER_H_ */
