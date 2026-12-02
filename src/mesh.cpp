#include "meshkit/mesh.hpp"

#include "meshkit/error.hpp"

#include <string>
#include <utility>

namespace meshkit {

Mesh::Mesh(std::vector<Vec3> vertices, std::vector<Triangle> faces)
    : vertices_(std::move(vertices)), faces_(std::move(faces)) {}

Index Mesh::add_vertex(const Vec3& p) {
    vertices_.push_back(p);
    return static_cast<Index>(vertices_.size() - 1);
}

Index Mesh::add_face(Index a, Index b, Index c) {
    faces_.push_back({a, b, c});
    return static_cast<Index>(faces_.size() - 1);
}

void Mesh::clear() noexcept {
    vertices_.clear();
    faces_.clear();
}

void Mesh::reserve(std::size_t vertices, std::size_t faces) {
    vertices_.reserve(vertices);
    faces_.reserve(faces);
}

void Mesh::validate() const {
    const std::size_t n = vertices_.size();
    for (std::size_t f = 0; f < faces_.size(); ++f) {
        for (Index v : faces_[f]) {
            if (v >= n) {
                throw MeshError("face " + std::to_string(f) + " references vertex " +
                                std::to_string(v) + " but the mesh has only " + std::to_string(n) +
                                " vertices");
            }
        }
    }
}

std::size_t Mesh::remove_degenerate_faces() {
    const std::size_t before = faces_.size();
    std::size_t out = 0;
    for (const Triangle& t : faces_) {
        if (t[0] != t[1] && t[1] != t[2] && t[0] != t[2]) {
            faces_[out++] = t;
        }
    }
    faces_.resize(out);
    return before - out;
}

std::size_t Mesh::remove_unreferenced_vertices() {
    std::vector<Index> remap(vertices_.size(), kInvalidIndex);
    for (const Triangle& t : faces_) {
        for (Index v : t) {
            remap[v] = 0; // mark as used
        }
    }
    std::vector<Vec3> kept;
    kept.reserve(vertices_.size());
    for (std::size_t v = 0; v < vertices_.size(); ++v) {
        if (remap[v] != kInvalidIndex) {
            remap[v] = static_cast<Index>(kept.size());
            kept.push_back(vertices_[v]);
        }
    }
    const std::size_t removed = vertices_.size() - kept.size();
    for (Triangle& t : faces_) {
        for (Index& v : t) {
            v = remap[v];
        }
    }
    vertices_ = std::move(kept);
    return removed;
}

} // namespace meshkit
