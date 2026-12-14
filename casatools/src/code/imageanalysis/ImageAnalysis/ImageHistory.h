#ifndef IMAGEANALYSIS_IMAGEHISTORY_H
#define IMAGEANALYSIS_IMAGEHISTORY_H

#include <string>

#include <imageanalysis/ImageTypedefs.h>

#include <casacore/casa/namespace.h>

namespace casac {

class variant;

}

namespace casa {

template <class T> class ImageHistory {
    // <summary>
    // Top level interface accessing image history data.
    // </summary>

    // <reviewed reviewer="" date="" tests="" demos="">
    // </reviewed>

    // <prerequisite>
    // </prerequisite>

    // <etymology>
    // Image History access
    // </etymology>

    // <synopsis>
    // Top level interface for accessing image history.
    // </synopsis>

public:

    ImageHistory() = delete;
    
    ImageHistory(const SPIIT image);

    // destructor
    ~ImageHistory() {}

    // add a line to the history
    void addHistory(
        const std::string& origin, const std::string& history
    );

    void addHistory(
        const casacore::LogOrigin& origin, const std::string& history
    );
    // add multiple history lines, all which have the same origin
    void addHistory(
        const std::string& origin,
        const std::vector<std::string>& history
    );

    void addHistory(
        const casacore::LogOrigin& origin,
        const std::vector<std::string>& history
    );

    void addHistory(
        const std::vector<std::pair<casacore::LogOrigin, std::string> >& history
    );

    void addHistory(
        const std::vector<std::pair<std::string, std::string>>& history
    );

    // erase all messages. Cannot be undone!
    void clear();

    std::vector<std::string> get(bool list) const;
    std::vector<std::string> getAsStdStrings(bool list) const;

    // return a vector<String> containing a formatted application 
    // summary. Nothing is written to them image that is useful for
    // history writing.
    static std::vector<std::pair<std::string, std::string>>
    getApplicationHistory(
        const casacore::LogOrigin& origin, const std::string& taskname,
        const vector<std::string>& paramNames,
        const vector<casac::variant>& paramValues,
        const std::string& imageName
    );

    // <group>
    //Append the specified image's history to this image's history
    template <class U> void append(SPCIIU image);

    template <class U> void append(SPIIU image);
    // </group>

    std::string getClass() const { const static std::string s = "ImageHistory"; return s; }

    casacore::LogIO& getLogSink();

private:

    const SPIIT _image;

};
}

#ifndef AIPS_NO_TEMPLATE_SRC
#include <imageanalysis/ImageAnalysis/ImageHistory.tcc>
#endif

#endif
