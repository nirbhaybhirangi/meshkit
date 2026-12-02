#include "meshkit/generators.hpp"

#include "meshkit/error.hpp"

#include <gtest/gtest.h>

#include <map>
#include <utility>

using namespace meshkit;

namespace {

/// True if every directed edge (a,b) is matched by exactly one (b,a): the
/// mesh is closed and consistently oriented.
bool closed_and_oriented(const Mesh& m) {
    std::map<std::pair<Index, Index>, int> directed;
    for (const Triangle& t : m.faces()) {
        for (int k = 0; k < 3; ++k) {
            ++directed[{t[k], t[(k + 1) % 3]}];
        }
    }
    for (const auto& kv : directed) {
        auto twin = directed.find({kv.first.second, kv.first.first});
        if (kv.second != 1 || twin == directed.end() || twin->second != 1) {
            return false;
        }
    }
    return true;
}

} // namespace

TEST(Generators, CubeCounts) {
    const Mesh c = make_cube(2.0);
    EXPECT_EQ(c.num_vertices(), 8u);
    EXPECT_EQ(c.num_faces(), 12u);
    EXPECT_EQ(c.vertex(7), Vec3(1, 1, 1));
    EXPECT_TRUE(closed_and_oriented(c));
}

TEST(Generators, IcosphereCountsAndRadius) {
    for (unsigned level = 0; level <= 4; ++level) {
        const Mesh s = make_icosphere(2.5, level);
        const std::size_t p = std::size_t{1} << (2 * level); // 4^level
        EXPECT_EQ(s.num_faces(), 20 * p);
        EXPECT_EQ(s.num_vertices(), 10 * p + 2);
        EXPECT_TRUE(closed_and_oriented(s));
        for (const Vec3& v : s.vertices()) {
            ASSERT_NEAR(norm(v), 2.5, 1e-12);
        }
    }
}

TEST(Generators, UvSphereAndTorusAreClosed) {
    const Mesh uv = make_uv_sphere(1.0, 16, 8);
    EXPECT_EQ(uv.num_vertices(), 16u * 7u + 2u);
    EXPECT_EQ(uv.num_faces(), 2u * 16u * 7u);
    EXPECT_TRUE(closed_and_oriented(uv));

    const Mesh torus = make_torus(1.0, 0.25, 24, 12);
    EXPECT_EQ(torus.num_vertices(), 24u * 12u);
    EXPECT_EQ(torus.num_faces(), 2u * 24u * 12u);
    EXPECT_TRUE(closed_and_oriented(torus));
}

TEST(Generators, GridIsOpen) {
    const Mesh g = make_grid(4);
    EXPECT_EQ(g.num_vertices(), 25u);
    EXPECT_EQ(g.num_faces(), 32u);
    EXPECT_FALSE(closed_and_oriented(g));
}

TEST(Generators, InvalidParametersThrow) {
    EXPECT_THROW(make_cube(0.0), MeshError);
    EXPECT_THROW(make_uv_sphere(1.0, 2, 8), MeshError);
    EXPECT_THROW(make_torus(0.2, 0.5), MeshError);
    EXPECT_THROW(make_icosphere(1.0, 12), MeshError);
}

TEST(Generators, PerturbIsDeterministic) {
    Mesh a = make_icosphere(1.0, 2);
    Mesh b = a;
    perturb_vertices(a, 0.01, 42);
    perturb_vertices(b, 0.01, 42);
    EXPECT_EQ(a.vertices(), b.vertices());
    EXPECT_NE(a.vertices(), make_icosphere(1.0, 2).vertices());
}
