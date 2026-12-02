#pragma once

#include "meshkit/mesh.hpp"

#include <iosfwd>
#include <string>

namespace meshkit {

enum class StlFormat { Ascii, Binary };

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

// ---------------------------------------------------------------------------
// STL (ASCII and binary)
// ---------------------------------------------------------------------------

/// Reads ASCII or binary STL; the format is detected from the content.
/// STL stores a triangle soup, so vertices with bit-identical coordinates are
/// merged to recover an indexed mesh.
Mesh read_stl(std::istream& in);

/// Writes STL. Binary output is little-endian regardless of the host.
void write_stl(std::ostream& out, const Mesh& mesh, StlFormat format = StlFormat::Binary);

Mesh load_stl(const std::string& path);
void save_stl(const std::string& path, const Mesh& mesh, StlFormat format = StlFormat::Binary);

// ---------------------------------------------------------------------------
// Format dispatch by file extension (.obj / .stl, case-insensitive)
// ---------------------------------------------------------------------------

Mesh load_mesh(const std::string& path);
void save_mesh(const std::string& path, const Mesh& mesh, StlFormat stl_format = StlFormat::Binary);

/// Lower-case extension including the dot (".obj"), or "" if there is none.
std::string file_extension(const std::string& path);

} // namespace meshkit
