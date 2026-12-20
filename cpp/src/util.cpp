// Logging for pandia-cpp (see util.hpp).
#include "util.hpp"

#include <mutex>

namespace pandia {

int g_verbosity = 1;

namespace {
std::mutex g_log_mutex;  // keeps lines from different threads whole

void emit(const char* level, const std::string& msg) {
    std::lock_guard<std::mutex> lock(g_log_mutex);
    std::fprintf(stderr, "pandia: %s: %s\n", level, msg.c_str());
    std::fflush(stderr);
}
}  // namespace

void log_info(const std::string& msg) {
    if (g_verbosity >= 1) emit("INFO", msg);
}

void log_warn(const std::string& msg) { emit("WARNING", msg); }

void log_debug(const std::string& msg) {
    if (g_verbosity >= 2) emit("DEBUG", msg);
}

}  // namespace pandia
