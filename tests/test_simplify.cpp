#include "meshkit/error.hpp"
#include "meshkit/generators.hpp"
#include "meshkit/geometry.hpp"
#include "meshkit/half_edge.hpp"
#include "meshkit/simplify.hpp"
#include "meshkit/topology.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

using namespace meshkit;

namespace {

void expect_closed_manifold(const Mesh& m, long genus) {
    const TopologyReport r = analyze_topology(m);
    EXPECT_TRUE(r.watertight());
    EXPECT_TRUE(r.oriented());
    EXPECT_EQ(r.components, 1u);
    ASSERT_TRUE(r.genus().has_value());
    EXPECT_EQ(*r.genus(), genus);
    std::string why;
    EXPECT_TRUE(HalfEdgeMesh(m).check_invariants(&why)) << why;
}

} // namespace

TEST(Simplify, HitsTargetRatioOnIcosphere) {
    Mesh m = make_icosphere(1.0, 4); // 5120 faces
    SimplifyOptions opt;
    opt.target_ratio = 0.1;
    const SimplifyResult r = simplify(m, opt);
    EXPECT_EQ(r.faces_before, 5120u);
    EXPECT_LE(m.num_faces(), 512u);
    EXPECT_GE(m.num_faces(), 510u); // each collapse removes two faces
    EXPECT_EQ(r.faces_after, m.num_faces());
    EXPECT_EQ(m.num_vertices(), m.num_faces() / 2 + 2); // Euler: V = F/2 + 2
}

TEST(Simplify, HitsExplicitFaceCount) {
    Mesh m = make_icosphere(1.0, 3);
    SimplifyOptions opt;
    opt.target_faces = 300;
    simplify(m, opt);
    EXPECT_LE(m.num_faces(), 300u);
    EXPECT_GE(m.num_faces(), 298u);
}

TEST(Simplify, StaysWatertightManifoldAndUnflipped) {
    for (double ratio : {0.1, 0.02}) {
        Mesh m = make_icosphere(1.0, 4);
        SimplifyOptions opt;
        opt.target_ratio = ratio;
        simplify(m, opt);
        expect_closed_manifold(m, 0);
        // On a sphere centred at the origin every outward normal points away
        // from the centre; a flipped face would point inwards.
        for (Index f = 0; f < m.num_faces(); ++f) {
            const Triangle& t = m.face(f);
            const Vec3 c = (m.vertex(t[0]) + m.vertex(t[1]) + m.vertex(t[2])) / 3.0;
            ASSERT_GT(dot(face_normal(m, f), normalized(c)), 0.5) << "face " << f;
        }
        EXPECT_GT(signed_volume(m), 0.0);
    }
}

TEST(Simplify, GeometricErrorStaysBounded) {
    const Mesh original = make_icosphere(1.0, 4);
    for (double ratio : {0.1, 0.02}) {
        Mesh m = original;
        SimplifyOptions opt;
        opt.target_ratio = ratio;
        simplify(m, opt);
        const double h = hausdorff_distance(original, m);
        double max_radial = 0.0;
        for (const Vec3& v : m.vertices()) {
            max_radial = std::max(max_radial, std::abs(norm(v) - 1.0));
        }
        std::printf("[ measured ] ratio %.2f: %zu faces, Hausdorff %.4f, max |r-1| %.4f\n", ratio,
                    m.num_faces(), h, max_radial);
        // Bounds are loose multiples of the chord error of a sphere tessellated
        // with that many faces (about 0.02 at 512 faces, 0.1 at 102 faces).
        EXPECT_LT(h, ratio > 0.05 ? 0.03 : 0.12);
        EXPECT_LT(max_radial, ratio > 0.05 ? 0.02 : 0.08);
    }
}

TEST(Simplify, PreservesTorusGenus) {
    Mesh m = make_torus(1.0, 0.35, 48, 24);
    SimplifyOptions opt;
    opt.target_ratio = 0.2;
    simplify(m, opt);
    expect_closed_manifold(m, 1);
}

TEST(Simplify, KeepsBoundaryOfOpenGrid) {
    Mesh m = make_grid(20); // flat 1 x 1 square
    SimplifyOptions opt;
    opt.target_ratio = 0.1;
    simplify(m, opt);
    EXPECT_LT(m.num_faces(), 200u);
    const TopologyReport r = analyze_topology(m);
    EXPECT_EQ(r.boundary_loops, 1u);
    EXPECT_TRUE(r.manifold());
    EXPECT_NEAR(surface_area(m), 1.0, 1e-9); // the square keeps its outline
    for (const Vec3& v : m.vertices()) {
        ASSERT_NEAR(v.z, 0.0, 1e-9);
    }
}

TEST(Simplify, MaxErrorStopsEarly) {
    Mesh m = make_icosphere(1.0, 3);
    SimplifyOptions opt;
    opt.target_ratio = 0.01;
    opt.max_error = 1e-7;
    const SimplifyResult r = simplify(m, opt);
    EXPECT_GT(m.num_faces(), 100u);
    EXPECT_LE(r.max_cost, 1e-7);
}

TEST(Simplify, RejectsNonManifoldInput) {
    Mesh fin({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}},
             {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}});
    EXPECT_THROW(simplify(fin), TopologyError);
    Mesh cube = make_cube();
    SimplifyOptions bad;
    bad.target_ratio = 1.5;
    EXPECT_THROW(simplify(cube, bad), MeshError);
}
