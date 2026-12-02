#pragma once

// Helpers shared by the file-format readers. Internal header, not installed.

#include "meshkit/error.hpp"

#include <fstream>
#include <ios>
#include <sstream>
#include <string>

namespace meshkit::detail {

/// Reads the remainder of a stream into memory. Parsing from a contiguous
/// buffer is much faster than extracting token by token from the stream.
inline std::string read_all(std::istream& in) {
    std::ostringstream ss;
    ss << in.rdbuf();
    if (in.bad()) {
        throw IoError("error while reading input stream");
    }
    return ss.str();
}

inline std::ifstream open_for_reading(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw IoError("cannot open '" + path + "' for reading");
    }
    return in;
}

inline std::ofstream open_for_writing(const std::string& path) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) {
        throw IoError("cannot open '" + path + "' for writing");
    }
    return out;
}

inline void check_written(std::ostream& out, const std::string& path) {
    out.flush();
    if (!out) {
        throw IoError("error while writing '" + path + "'");
    }
}

inline bool is_space(char c) {
    return c == ' ' || c == '\t' || c == '\r' || c == '\v' || c == '\f';
}

} // namespace meshkit::detail
