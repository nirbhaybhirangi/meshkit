#include "meshkit/error.hpp"
#include "meshkit/generators.hpp"
#include "meshkit/topology.hpp"
#include "meshkit/union_find.hpp"
#include "meshkit/weld.hpp"

#include <gtest/gtest.h>

#include <utility>
#include <vector>

using namespace meshkit;

namespace {

/// Appends `b` to `a` as a separate piece.
Mesh merge(const Mesh& a, const Mesh& b, const Vec3& offset) {
    Mesh out = a;
    const Index base = static_cast<Index>(a.num_vertices());
    for (const Vec3& v : b.vertices()) {
        out.add_vertex(v + offset);
    }
    for (const Triangle& t : b.faces()) {
        out.add_face(t[0] + base, t[1] + base, t[2] + base);
    }
    return out;
}

/// Every face gets its own three vertices, like an STL triangle soup.
Mesh explode(const Mesh& m) {
    Mesh soup;
    for (const Triangle& t : m.faces()) {
        const Index a = soup.add_vertex(m.vertex(t[0]));
        const Index b = soup.add_vertex(m.vertex(t[1]));
        const Index c = soup.add_vertex(m.vertex(t[2]));
        soup.add_face(a, b, c);
    }
    return soup;
}

} // namespace

TEST(UnionFind, UniteFindAndCount) {
    UnionFind uf(6);
    EXPECT_EQ(uf.count(), 6u);
    EXPECT_TRUE(uf.unite(0, 1));
    EXPECT_TRUE(uf.unite(2, 3));
    EXPECT_FALSE(uf.unite(1, 0)); // already joined
    EXPECT_TRUE(uf.unite(1, 3));
    EXPECT_EQ(uf.count(), 3u); // {0,1,2,3} {4} {5}
    EXPECT_TRUE(uf.connected(0, 2));
    EXPECT_FALSE(uf.connected(0, 4));
}

TEST(UnionFind, LongChainCompresses) {
    const std::size_t n = 100000;
    UnionFind uf(n);
    for (std::size_t i = 1; i < n; ++i) {
        uf.unite(i - 1, i);
    }
    EXPECT_EQ(uf.count(), 1u);
    const std::size_t root = uf.find(n - 1);
    for (std::size_t i = 0; i < n; i += 997) {
        EXPECT_EQ(uf.find(i), root);
    }
}

TEST(Topology, CubeIsWatertightGenusZero) {
    const TopologyReport r = analyze_topology(make_cube());
    EXPECT_EQ(r.vertices, 8u);
    EXPECT_EQ(r.edges, 18u);
    EXPECT_EQ(r.faces, 12u);
    EXPECT_EQ(r.euler_characteristic, 2);
    EXPECT_TRUE(r.watertight());
    EXPECT_TRUE(r.oriented());
    EXPECT_EQ(r.components, 1u);
    ASSERT_TRUE(r.genus().has_value());
    EXPECT_EQ(*r.genus(), 0);
}

TEST(Topology, TorusHasGenusOne) {
    const TopologyReport r = analyze_topology(make_torus(1.0, 0.3, 32, 16));
    EXPECT_EQ(r.euler_characteristic, 0);
    EXPECT_TRUE(r.watertight());
    ASSERT_TRUE(r.genus().has_value());
    EXPECT_EQ(*r.genus(), 1);
}

TEST(Topology, EulerCharacteristicOfSpheres) {
    EXPECT_EQ(euler_characteristic(make_icosphere(1.0, 4)), 2);
    EXPECT_EQ(euler_characteristic(make_uv_sphere(1.0, 20, 10)), 2);
}

TEST(Topology, TwoDisjointCubesAreTwoComponents) {
    const Mesh two = merge(make_cube(), make_cube(), {3, 0, 0});
    const ComponentLabels labels = connected_components(two);
    EXPECT_EQ(labels.count, 2u);
    EXPECT_EQ(labels.face_component.front(), 0u);
    EXPECT_EQ(labels.face_component.back(), 1u);

    const TopologyReport r = analyze_topology(two);
    EXPECT_EQ(r.components, 2u);
    EXPECT_EQ(r.euler_characteristic, 4);
    EXPECT_EQ(*r.genus(), 0);
}

TEST(Topology, CubePlusTorusSumsGenus) {
    const TopologyReport r = analyze_topology(merge(make_torus(), make_cube(), {5, 0, 0}));
    EXPECT_EQ(r.components, 2u);
    EXPECT_EQ(*r.genus(), 1);
}

TEST(Topology, OpenGridHasBoundary) {
    const TopologyReport r = analyze_topology(make_grid(6));
    EXPECT_FALSE(r.closed());
    EXPECT_FALSE(r.watertight());
    EXPECT_TRUE(r.manifold());
    EXPECT_EQ(r.boundary_edges, 24u);
    EXPECT_EQ(r.boundary_loops, 1u);
    EXPECT_EQ(r.euler_characteristic, 1); // a disc
    EXPECT_EQ(*r.genus(), 0);
}

TEST(Topology, DetectsNonManifoldVertexAndEdge) {
    const Mesh bowtie({{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {-1, 0, 0}, {-1, -1, 0}},
                      {{0, 1, 2}, {0, 3, 4}});
    EXPECT_EQ(non_manifold_vertices(bowtie), (std::vector<Index>{0}));
    EXPECT_TRUE(analyze_topology(bowtie).edge_manifold());
    EXPECT_FALSE(analyze_topology(bowtie).vertex_manifold());

    const Mesh fin({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}},
                   {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}});
    const TopologyReport r = analyze_topology(fin);
    EXPECT_EQ(r.non_manifold_edges, 1u);
    EXPECT_FALSE(r.genus().has_value());
    EXPECT_FALSE(is_watertight(fin));
}

TEST(Topology, DetectsInconsistentOrientation) {
    Mesh c = make_cube();
    std::swap(c.faces()[0][1], c.faces()[0][2]);
    const TopologyReport r = analyze_topology(c);
    EXPECT_EQ(r.inconsistent_edges, 3u);
    EXPECT_FALSE(r.oriented());
    EXPECT_TRUE(r.closed());
}

TEST(Topology, CountsIsolatedVertices) {
    Mesh c = make_cube();
    c.add_vertex({9, 9, 9});
    const TopologyReport r = analyze_topology(c);
    EXPECT_EQ(r.isolated_vertices, 1u);
    EXPECT_EQ(r.vertices, 8u);
    EXPECT_EQ(r.euler_characteristic, 2);
}

TEST(Weld, MergesTriangleSoupBackIntoClosedCube) {
    Mesh soup = explode(make_cube());
    ASSERT_EQ(soup.num_vertices(), 36u);
    EXPECT_FALSE(is_watertight(soup));
    // Simulate float rounding noise far below epsilon.
    for (std::size_t i = 0; i < soup.num_vertices(); ++i) {
        soup.vertices()[i].x += (i % 2 == 0 ? 1e-9 : -1e-9);
    }
    const WeldResult res = weld_vertices(soup, 1e-6);
    EXPECT_EQ(res.merged_vertices, 28u);
    EXPECT_EQ(res.removed_faces, 0u);
    EXPECT_EQ(soup.num_vertices(), 8u);
    EXPECT_TRUE(is_watertight(soup));
}

TEST(Weld, RespectsEpsilonAndDropsCollapsedFaces) {
    Mesh m({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0.0005, 0, 0}, {0.1, 0, 0}},
           {{0, 1, 2}, {0, 3, 2}, {0, 4, 2}});
    const WeldResult res = weld_vertices(m, 0.001);
    EXPECT_EQ(res.merged_vertices, 1u); // vertex 3 joins vertex 0; vertex 4 is too far
    EXPECT_EQ(res.removed_faces, 1u);   // face (0, 3, 2) collapsed
    EXPECT_EQ(m.num_faces(), 2u);
    EXPECT_THROW(weld_vertices(m, 0.0), MeshError);
}
