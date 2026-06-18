//# DeconvLogger.h: Casacore-free logging facility for deconvolver classes
//#
//# Phase 3 replacement for casacore LogIO / LogOrigin / WHERE.
//# Provides a thread-safe, injectable std::function-based logger that
//# deconvolver classes can use independently of casacore.
//#
//# Usage (in deconvolver .cc files):
//#
//#   #include <synthesis/ImagerObjects/DeconvLogger.h>
//#
//#   // Use default stderr logger:
//#   casa::deconv_log::warn("SDAlgorithmAAspClean::takeOneStep",
//#                          "AspClean stopped because it is diverging");
//#
//#   // Install a custom logger (e.g. from Python via pybind11):
//#   casa::deconv_log::setLogger(
//#       [](const std::string& level,
//#          const std::string& origin,
//#          const std::string& msg) {
//#           py::print(level + " [" + origin + "] " + msg);
//#       });

#ifndef SYNTHESIS_DECONVLOGGER_H
#define SYNTHESIS_DECONVLOGGER_H

#include <functional>
#include <iostream>
#include <string>

namespace casa {
namespace deconv_log {

// ---------------------------------------------------------------------------
// LogFn: signature of a user-supplied log callback
//   level  — "WARN", "INFO", "DEBUG", "ERROR"
//   origin — class::method string (e.g. "SDAlgorithmAAspClean::takeOneStep")
//   msg    — human-readable message
// ---------------------------------------------------------------------------
using LogFn = std::function<void(const std::string& level,
                                  const std::string& origin,
                                  const std::string& msg)>;

// ---------------------------------------------------------------------------
// Internal state — one global log function, defaulting to std::cerr output.
// ---------------------------------------------------------------------------
namespace detail {

inline LogFn& currentLogger() {
    static LogFn fn = [](const std::string& level,
                          const std::string& origin,
                          const std::string& msg) {
        std::cerr << level << " [" << origin << "] " << msg << "\n";
    };
    return fn;
}

} // namespace detail

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Replace the active logger (pass nullptr to restore the default stderr one).
inline void setLogger(LogFn fn) {
    if (fn)
        detail::currentLogger() = std::move(fn);
    else
        detail::currentLogger() = [](const std::string& level,
                                      const std::string& origin,
                                      const std::string& msg) {
            std::cerr << level << " [" << origin << "] " << msg << "\n";
        };
}

/// Log at an arbitrary level.
inline void log(const std::string& level,
                const std::string& origin,
                const std::string& msg) {
    detail::currentLogger()(level, origin, msg);
}

/// Convenience wrappers.
inline void warn(const std::string& origin, const std::string& msg) {
    log("WARN",  origin, msg);
}
inline void info(const std::string& origin, const std::string& msg) {
    log("INFO",  origin, msg);
}
inline void debug(const std::string& origin, const std::string& msg) {
    log("DEBUG", origin, msg);
}

} // namespace deconv_log
} // namespace casa

#endif // SYNTHESIS_DECONVLOGGER_H
