#pragma once

#include "meshkit/mesh.hpp"

#include <cstddef>
#include <optional>
#include <vector>

namespace meshkit {

/// Summary of the combinatorial structure of a mesh. Works on any indexed
/// mesh, including non-manifold ones (unlike HalfEdgeMesh).
struct TopologyReport {
    std::size_t vertices = 0;          ///< vertices referenced by at least one face
    std::size_t isolated_vertices = 0; ///< vertices no face references
    std::size_t faces = 0;
    std::size_t edges = 0;              ///< unique undirected edges
    std::size_t boundary_edges = 0;     ///< edges with exactly one face
    std::size_t non_manifold_edges = 0; ///< edges with more than two faces
    std::size_t inconsistent_edges = 0; ///< two faces traverse the edge in the same direction
    std::size_t non_manifold_vertices = 0;
    std::size_t boundary_loops = 0;
    std::size_t components = 0;
    long euler_characteristic = 0; ///< V - E + F

    bool edge_manifold() const { return non_manifold_edges == 0; }
    bool vertex_manifold() const { return non_manifold_vertices == 0; }
    bool manifold() const { return edge_manifold() && vertex_manifold(); }
    bool closed() const { return boundary_edges == 0; }
    bool oriented() const { return inconsistent_edges == 0; }
    /// Closed 2-manifold: no boundary, no non-manifold edges or vertices.
    bool watertight() const { return closed() && manifold() && faces > 0; }

    /// Total genus over all components, from chi = 2C - 2g - B. Only defined
    /// for oriented manifold meshes; std::nullopt otherwise.
    std::optional<long> genus() const;
};

TopologyReport analyze_topology(const Mesh& mesh);

struct ComponentLabels {
    std::size_t count = 0;
    std::vector<Index> face_component; ///< component id in [0, count) per face
};

/// Connected components of the face graph (faces sharing a vertex are
/// connected), computed with union-find over vertices.
ComponentLabels connected_components(const Mesh& mesh);

/// Vertices whose incident faces form more than one edge-connected fan, or
/// that touch a non-manifold edge.
std::vector<Index> non_manifold_vertices(const Mesh& mesh);

long euler_characteristic(const Mesh& mesh);
bool is_watertight(const Mesh& mesh);

} // namespace meshkit
