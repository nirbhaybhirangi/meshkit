#pragma once

#include "meshkit/mesh.hpp"

#include <cstddef>

namespace meshkit {

struct WeldResult {
    std::size_t merged_vertices = 0; ///< vertices replaced by an earlier one
    std::size_t removed_faces = 0;   ///< faces that became degenerate
};

/// Merges vertices closer than `epsilon` and re-indexes the faces, using a
/// spatial hash grid with cell size epsilon. Vertices are processed in order
/// and each joins the nearest earlier representative within epsilon, so the
/// result does not chain (a-b-c with |a-c| > epsilon stays two vertices).
/// Faces that collapse (two corners merged) are removed.
/// Typical use: turning an STL triangle soup with rounding noise into a
/// connected mesh.
WeldResult weld_vertices(Mesh& mesh, double epsilon);

} // namespace meshkit
