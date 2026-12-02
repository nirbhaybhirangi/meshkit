#include "meshkit/error.hpp"
#include "meshkit/generators.hpp"
#include "meshkit/half_edge.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <set>
#include <string>

using namespace meshkit;

namespace {

void expect_valid(const HalfEdgeMesh& hm) {
    std::string why;
    EXPECT_TRUE(hm.check_invariants(&why)) << why;
}

} // namespace

TEST(HalfEdge, TwinAndNextInvariantsOnClosedMeshes) {
    for (const Mesh& m : {make_cube(), make_icosphere(1.0, 3), make_torus(), make_uv_sphere()}) {
        const HalfEdgeMesh hm(m);
        expect_valid(hm);
        ASSERT_EQ(hm.num_half_edges(), 3 * m.num_faces()); // closed: no boundary half-edges
        for (Index h = 0; h < hm.num_half_edges(); ++h) {
            ASSERT_EQ(hm.twin(hm.twin(h)), h);
            ASSERT_NE(hm.twin(h), h);
            ASSERT_EQ(hm.next(hm.next(hm.next(h))), h);
            ASSERT_EQ(hm.origin(hm.twin(h)), hm.target(h));
            ASSERT_EQ(hm.face(hm.next(h)), hm.face(h));
        }
        EXPECT_TRUE(hm.boundary_loops().empty());
    }
}

TEST(HalfEdge, IcosphereValences) {
    const HalfEdgeMesh hm(make_icosphere(1.0, 2));
    std::size_t valence5 = 0;
    for (Index v = 0; v < hm.num_vertices(); ++v) {
        const std::size_t k = hm.valence(v);
        ASSERT_TRUE(k == 5 || k == 6) << "vertex " << v << " valence " << k;
        valence5 += (k == 5);
        EXPECT_TRUE(hm.is_manifold_vertex(v));
        EXPECT_FALSE(hm.is_boundary_vertex(v));
    }
    EXPECT_EQ(valence5, 12u); // the original icosahedron corners
}

TEST(HalfEdge, OneRingOfCubeCorner) {
    const HalfEdgeMesh hm(make_cube());
    // Vertex 0 = (-,-,-) is connected to 1, 2, 4 by cube edges and to the
    // face-diagonal vertices 5 and 6 (see make_cube's triangulation).
    std::vector<Index> ring = hm.one_ring(0);
    std::sort(ring.begin(), ring.end());
    EXPECT_EQ(ring, (std::vector<Index>{1, 2, 4, 5, 6}));
    EXPECT_EQ(hm.vertex_faces(0).size(), 5u);
}

TEST(HalfEdge, OpenGridHasOneBoundaryLoop) {
    const unsigned n = 5;
    const HalfEdgeMesh hm(make_grid(n));
    expect_valid(hm);
    const auto loops = hm.boundary_loops();
    ASSERT_EQ(loops.size(), 1u);
    EXPECT_EQ(loops[0].size(), 4u * n);
    EXPECT_EQ(hm.num_half_edges(), 3 * hm.num_faces() + 4 * n);

    // Boundary half-edges form a cycle of their own.
    for (Index h = static_cast<Index>(3 * hm.num_faces()); h < hm.num_half_edges(); ++h) {
        ASSERT_TRUE(hm.is_boundary_half_edge(h));
        ASSERT_TRUE(hm.is_boundary_half_edge(hm.next(h)));
        ASSERT_FALSE(hm.is_boundary_half_edge(hm.twin(h)));
    }
    std::size_t boundary_vertices = 0;
    for (Index v = 0; v < hm.num_vertices(); ++v) {
        boundary_vertices += hm.is_boundary_vertex(v);
    }
    EXPECT_EQ(boundary_vertices, 4u * n);
    EXPECT_EQ(hm.valence(0), 3u);     // corner with two triangles
    EXPECT_EQ(hm.valence(n), 2u);     // corner with one triangle
    EXPECT_EQ(hm.valence(n + 2), 6u); // interior vertex (1, 1)
}

TEST(HalfEdge, SingleTriangleBoundary) {
    const HalfEdgeMesh hm(Mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 1, 2}}));
    expect_valid(hm);
    ASSERT_EQ(hm.boundary_loops().size(), 1u);
    // The boundary loop runs opposite to the face orientation.
    EXPECT_EQ(hm.boundary_loops()[0], (std::vector<Index>{1, 0, 2}));
}

TEST(HalfEdge, DetectsNonManifoldVertex) {
    // Two triangles touching only at vertex 0 (a "bow tie").
    const Mesh bowtie({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {-1, 0, 0}, {-1, -1, 0}},
                      {{0, 1, 2}, {0, 3, 4}});
    const HalfEdgeMesh hm(bowtie);
    expect_valid(hm);
    EXPECT_FALSE(hm.is_manifold_vertex(0));
    EXPECT_TRUE(hm.is_manifold_vertex(1));
    EXPECT_EQ(hm.boundary_loops().size(), 2u);
}

TEST(HalfEdge, RejectsNonManifoldEdgeAndBadOrientation) {
    // Three faces on edge (0, 1).
    const Mesh fin({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}},
                   {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}});
    EXPECT_THROW(HalfEdgeMesh{fin}, TopologyError);

    // The second face traverses the shared edge (1, 2) in the same direction.
    const std::vector<Vec3> quad = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0}};
    const Mesh inconsistent(quad, {{0, 1, 2}, {1, 2, 3}});
    const Mesh consistent(quad, {{0, 1, 2}, {2, 1, 3}});
    EXPECT_THROW(HalfEdgeMesh{inconsistent}, TopologyError);
    EXPECT_NO_THROW(HalfEdgeMesh{consistent});
}

TEST(HalfEdge, RoundTripAndIsolatedVertex) {
    Mesh m = make_icosphere(1.0, 1);
    m.add_vertex({5, 5, 5}); // isolated
    const HalfEdgeMesh hm(m);
    EXPECT_TRUE(hm.is_isolated_vertex(static_cast<Index>(m.num_vertices() - 1)));
    EXPECT_EQ(hm.valence(static_cast<Index>(m.num_vertices() - 1)), 0u);
    const Mesh back = hm.to_mesh();
    EXPECT_EQ(back.vertices(), m.vertices());
    EXPECT_EQ(back.faces(), m.faces());
    EXPECT_EQ(hm.num_edges(), 3 * m.num_faces() / 2);
}
