#pragma once

#include "meshkit/mesh.hpp"

#include <iosfwd>
#include <string>

namespace meshkit {

// ---------------------------------------------------------------------------
// Wavefront OBJ
// ---------------------------------------------------------------------------

/// Parses `v` and `f` records. Texture coordinates, normals, groups, materials
/// and other records are skipped. Polygons are triangulated as a fan around
/// their first vertex, and negative (relative) indices are supported.
/// Throws ParseError with the offending line number on malformed input.
Mesh read_obj(std::istream& in);

/// Writes `v` and `f` records. `precision` is the number of significant digits
/// per coordinate; 17 guarantees an exact double round trip.
void write_obj(std::ostream& out, const Mesh& mesh, int precision = 9);

Mesh load_obj(const std::string& path);
void save_obj(const std::string& path, const Mesh& mesh, int precision = 9);

} // namespace meshkit
