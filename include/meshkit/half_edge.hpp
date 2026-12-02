#pragma once

#include "meshkit/mesh.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace meshkit {

/// Half-edge (doubly connected edge list) view of a triangle mesh.
///
/// Every undirected edge is split into two directed half-edges that point in
/// opposite directions and are each other's `twin`. A half-edge belongs to the
/// face on its left and links to the `next`/`prev` half-edge around that face.
///
/// Interior half-edges of face f are stored at indices 3f, 3f+1, 3f+2, so
/// `face_half_edge(f) == 3 * f`. Edges on the border of an open mesh get an
/// extra *boundary* half-edge with `face == kInvalidIndex`; boundary
/// half-edges are linked by next/prev into closed boundary loops. This keeps
/// every twin valid and lets one-ring traversal use the same rule everywhere.
///
/// Construction requires an edge-manifold, consistently oriented mesh (every
/// edge has at most two faces, traversed in opposite directions) and throws
/// TopologyError otherwise. Non-manifold *vertices* (two fans touching at one
/// vertex) are accepted and can be detected with is_manifold_vertex().
class HalfEdgeMesh {
public:
    explicit HalfEdgeMesh(const Mesh& mesh);

    std::size_t num_vertices() const noexcept { return positions_.size(); }
    std::size_t num_faces() const noexcept { return num_faces_; }
    std::size_t num_half_edges() const noexcept { return he_.size(); }
    std::size_t num_edges() const noexcept { return he_.size() / 2; }

    // --- navigation ---------------------------------------------------------
    Index twin(Index h) const { return he_[h].twin; }
    Index next(Index h) const { return he_[h].next; }
    Index prev(Index h) const { return he_[h].prev; }
    /// Vertex the half-edge starts from.
    Index origin(Index h) const { return he_[h].origin; }
    /// Vertex the half-edge points to.
    Index target(Index h) const { return he_[he_[h].twin].origin; }
    /// Face on the left, or kInvalidIndex for a boundary half-edge.
    Index face(Index h) const { return he_[h].face; }
    bool is_boundary_half_edge(Index h) const { return he_[h].face == kInvalidIndex; }

    /// An outgoing half-edge of v; a boundary one if v lies on the boundary.
    /// kInvalidIndex for isolated vertices.
    Index vertex_half_edge(Index v) const { return vertex_he_[v]; }
    Index face_half_edge(Index f) const { return 3 * f; }
    const Vec3& position(Index v) const { return positions_[v]; }

    // --- adjacency queries --------------------------------------------------
    bool is_boundary_vertex(Index v) const;
    bool is_isolated_vertex(Index v) const { return vertex_he_[v] == kInvalidIndex; }
    /// Number of edges incident to v (within its fan).
    std::size_t valence(Index v) const;
    /// Neighbouring vertices of v in rotational order (the one-ring).
    std::vector<Index> one_ring(Index v) const;
    /// Faces incident to v in rotational order.
    std::vector<Index> vertex_faces(Index v) const;
    /// False if the faces around v form more than one fan (a "bow tie").
    bool is_manifold_vertex(Index v) const;

    /// Every boundary loop as an ordered list of vertices.
    std::vector<std::vector<Index>> boundary_loops() const;

    /// Converts back to an indexed face set (same vertex and face order).
    Mesh to_mesh() const;

    /// Verifies the structural invariants (twin(twin(h)) == h, next/prev
    /// consistency, three half-edges per face, ...). Intended for tests.
    /// On failure returns false and, if `why` is given, a description.
    bool check_invariants(std::string* why = nullptr) const;

private:
    struct HalfEdge {
        Index origin = kInvalidIndex;
        Index twin = kInvalidIndex;
        Index next = kInvalidIndex;
        Index prev = kInvalidIndex;
        Index face = kInvalidIndex;
    };

    std::vector<HalfEdge> he_;
    std::vector<Index> vertex_he_;
    std::vector<std::size_t> outgoing_count_; // all outgoing half-edges per vertex
    std::vector<Vec3> positions_;
    std::size_t num_faces_ = 0;
};

} // namespace meshkit
