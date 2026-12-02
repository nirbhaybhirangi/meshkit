#pragma once

#include "meshkit/vec3.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace meshkit {

using Index = std::uint32_t;
using Triangle = std::array<Index, 3>;

/// Sentinel for "no element" in index-based structures.
constexpr Index kInvalidIndex = 0xFFFFFFFFu;

/// Indexed face set: a list of vertex positions and a list of triangles that
/// reference them by index. Faces are expected to be counter-clockwise when
/// seen from outside, so normals point outwards.
class Mesh {
  public:
    Mesh() = default;
    Mesh(std::vector<Vec3> vertices, std::vector<Triangle> faces);

    std::size_t num_vertices() const noexcept { return vertices_.size(); }
    std::size_t num_faces() const noexcept { return faces_.size(); }
    bool empty() const noexcept { return faces_.empty(); }

    const std::vector<Vec3>& vertices() const noexcept { return vertices_; }
    std::vector<Vec3>& vertices() noexcept { return vertices_; }
    const std::vector<Triangle>& faces() const noexcept { return faces_; }
    std::vector<Triangle>& faces() noexcept { return faces_; }

    const Vec3& vertex(Index v) const { return vertices_[v]; }
    const Triangle& face(Index f) const { return faces_[f]; }

    Index add_vertex(const Vec3& p);
    Index add_face(Index a, Index b, Index c);

    void clear() noexcept;
    void reserve(std::size_t vertices, std::size_t faces);

    /// Throws MeshError if a face references a vertex that does not exist.
    void validate() const;

    /// Removes faces that repeat a vertex index (zero-area by construction).
    /// Returns the number of faces removed.
    std::size_t remove_degenerate_faces();

    /// Drops vertices that no face references and re-indexes the faces.
    /// Returns the number of vertices removed.
    std::size_t remove_unreferenced_vertices();

  private:
    std::vector<Vec3> vertices_;
    std::vector<Triangle> faces_;
};

} // namespace meshkit
