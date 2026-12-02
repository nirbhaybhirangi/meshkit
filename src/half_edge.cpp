#include "meshkit/half_edge.hpp"

#include "meshkit/error.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>

namespace meshkit {
namespace {

std::uint64_t directed_key(Index a, Index b) {
    return (std::uint64_t{a} << 32) | b;
}

} // namespace

HalfEdgeMesh::HalfEdgeMesh(const Mesh& mesh)
    : vertex_he_(mesh.num_vertices(), kInvalidIndex), outgoing_count_(mesh.num_vertices(), 0),
      positions_(mesh.vertices()), num_faces_(mesh.num_faces()) {
    mesh.validate();
    const auto& faces = mesh.faces();
    he_.resize(3 * faces.size());

    // 1. Interior half-edges: three per face, linked in a cycle.
    std::unordered_map<std::uint64_t, Index> directed;
    directed.reserve(3 * faces.size());
    for (Index f = 0; f < faces.size(); ++f) {
        const Triangle& t = faces[f];
        if (t[0] == t[1] || t[1] == t[2] || t[0] == t[2]) {
            throw TopologyError("face " + std::to_string(f) + " is degenerate (repeated vertex)");
        }
        for (Index k = 0; k < 3; ++k) {
            const Index h = 3 * f + k;
            he_[h].origin = t[k];
            he_[h].face = f;
            he_[h].next = 3 * f + (k + 1) % 3;
            he_[h].prev = 3 * f + (k + 2) % 3;
            const bool inserted = directed.emplace(directed_key(t[k], t[(k + 1) % 3]), h).second;
            if (!inserted) {
                throw TopologyError("edge (" + std::to_string(t[k]) + ", " +
                                    std::to_string(t[(k + 1) % 3]) +
                                    ") is used twice in the same direction: the mesh is "
                                    "non-manifold or inconsistently oriented");
            }
        }
    }

    // 2. Twins. A half-edge without an opposite partner lies on the boundary,
    //    so we create a boundary half-edge (face = invalid) as its twin.
    const Index num_interior = static_cast<Index>(he_.size());
    for (Index h = 0; h < num_interior; ++h) {
        if (he_[h].twin != kInvalidIndex) {
            continue;
        }
        const Index a = he_[h].origin;
        const Index b = he_[he_[h].next].origin;
        auto it = directed.find(directed_key(b, a));
        if (it != directed.end()) {
            he_[h].twin = it->second;
            he_[it->second].twin = h;
        } else {
            HalfEdge boundary;
            boundary.origin = b;
            boundary.twin = h;
            he_.push_back(boundary);
            he_[h].twin = static_cast<Index>(he_.size() - 1);
        }
    }

    // 3. Link boundary half-edges into loops. For a boundary half-edge hb
    //    ending at vertex a, rotate around a through the faces of its fan
    //    until the next outgoing boundary half-edge is found.
    for (Index hb = num_interior; hb < he_.size(); ++hb) {
        Index t = he_[hb].twin; // interior, starts at a
        for (std::size_t guard = 0;; ++guard) {
            if (guard > he_.size()) {
                throw TopologyError("failed to close a boundary loop");
            }
            const Index candidate = he_[he_[t].prev].twin; // also starts at a
            if (he_[candidate].face == kInvalidIndex) {
                he_[hb].next = candidate;
                he_[candidate].prev = hb;
                break;
            }
            t = candidate;
        }
    }

    // 4. Vertex -> outgoing half-edge, preferring boundary half-edges so that
    //    rotation around a boundary vertex starts at the border.
    for (Index h = 0; h < he_.size(); ++h) {
        const Index v = he_[h].origin;
        ++outgoing_count_[v];
        if (vertex_he_[v] == kInvalidIndex || he_[h].face == kInvalidIndex) {
            vertex_he_[v] = h;
        }
    }
}

bool HalfEdgeMesh::is_boundary_vertex(Index v) const {
    const Index h = vertex_he_[v];
    return h != kInvalidIndex && he_[h].face == kInvalidIndex;
}

// Rotation rule used by all one-ring queries: if h leaves v, then
// next(twin(h)) is the following outgoing half-edge of v.

std::size_t HalfEdgeMesh::valence(Index v) const {
    const Index start = vertex_he_[v];
    if (start == kInvalidIndex) {
        return 0;
    }
    std::size_t n = 0;
    Index h = start;
    do {
        ++n;
        h = he_[he_[h].twin].next;
    } while (h != start);
    return n;
}

std::vector<Index> HalfEdgeMesh::one_ring(Index v) const {
    std::vector<Index> ring;
    const Index start = vertex_he_[v];
    if (start == kInvalidIndex) {
        return ring;
    }
    Index h = start;
    do {
        ring.push_back(target(h));
        h = he_[he_[h].twin].next;
    } while (h != start);
    return ring;
}

std::vector<Index> HalfEdgeMesh::vertex_faces(Index v) const {
    std::vector<Index> faces;
    const Index start = vertex_he_[v];
    if (start == kInvalidIndex) {
        return faces;
    }
    Index h = start;
    do {
        if (he_[h].face != kInvalidIndex) {
            faces.push_back(he_[h].face);
        }
        h = he_[he_[h].twin].next;
    } while (h != start);
    return faces;
}

bool HalfEdgeMesh::is_manifold_vertex(Index v) const {
    // A single fan reaches every outgoing half-edge of v by rotation.
    return valence(v) == outgoing_count_[v];
}

std::vector<std::vector<Index>> HalfEdgeMesh::boundary_loops() const {
    std::vector<std::vector<Index>> loops;
    std::vector<bool> visited(he_.size(), false);
    const Index first_boundary = static_cast<Index>(3 * num_faces_);
    for (Index h = first_boundary; h < he_.size(); ++h) {
        if (visited[h]) {
            continue;
        }
        std::vector<Index> loop;
        Index cur = h;
        do {
            visited[cur] = true;
            loop.push_back(he_[cur].origin);
            cur = he_[cur].next;
        } while (cur != h);
        loops.push_back(std::move(loop));
    }
    return loops;
}

Mesh HalfEdgeMesh::to_mesh() const {
    Mesh m;
    m.vertices() = positions_;
    m.faces().reserve(num_faces_);
    for (Index f = 0; f < num_faces_; ++f) {
        m.add_face(he_[3 * f].origin, he_[3 * f + 1].origin, he_[3 * f + 2].origin);
    }
    return m;
}

bool HalfEdgeMesh::check_invariants(std::string* why) const {
    auto fail = [why](const std::string& msg) {
        if (why != nullptr) {
            *why = msg;
        }
        return false;
    };
    for (Index h = 0; h < he_.size(); ++h) {
        const HalfEdge& e = he_[h];
        const std::string id = "half-edge " + std::to_string(h) + ": ";
        if (e.twin == kInvalidIndex || e.next == kInvalidIndex || e.prev == kInvalidIndex) {
            return fail(id + "unset link");
        }
        if (e.twin == h || he_[e.twin].twin != h) {
            return fail(id + "twin(twin(h)) != h");
        }
        if (he_[e.next].prev != h || he_[e.prev].next != h) {
            return fail(id + "next/prev mismatch");
        }
        if (he_[e.next].origin != he_[e.twin].origin) {
            return fail(id + "next(h) does not start where h ends");
        }
        if (he_[e.next].face != e.face) {
            return fail(id + "next(h) lies in a different face");
        }
        if (e.face != kInvalidIndex && he_[he_[e.next].next].next != h) {
            return fail(id + "face is not a triangle (next^3 != h)");
        }
    }
    for (Index v = 0; v < vertex_he_.size(); ++v) {
        if (vertex_he_[v] != kInvalidIndex && he_[vertex_he_[v]].origin != v) {
            return fail("vertex " + std::to_string(v) + ": outgoing half-edge has wrong origin");
        }
    }
    return true;
}

} // namespace meshkit
