#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>

namespace meshkit {

/// Base class for every error thrown by meshkit.
class MeshError : public std::runtime_error {
  public:
    using std::runtime_error::runtime_error;
};

/// A file could not be opened, read or written.
class IoError : public MeshError {
  public:
    using MeshError::MeshError;
};

/// A file was readable but its contents are malformed. `line()` is the
/// 1-based line number for text formats and 0 when it does not apply.
class ParseError : public MeshError {
  public:
    ParseError(const std::string& message, std::size_t line = 0)
        : MeshError(line > 0 ? "line " + std::to_string(line) + ": " + message : message),
          line_(line) {}

    std::size_t line() const noexcept { return line_; }

  private:
    std::size_t line_;
};

/// The mesh does not satisfy a structural precondition of an algorithm, for
/// example a half-edge structure was requested for a non-manifold mesh.
class TopologyError : public MeshError {
  public:
    using MeshError::MeshError;
};

} // namespace meshkit
