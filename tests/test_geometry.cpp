#include "meshkit/generators.hpp"
#include "meshkit/geometry.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <utility>

using namespace meshkit;

namespace {
constexpr double kPi = 3.14159265358979323846;
}

TEST(Geometry, UnitCubeAreaVolumeAndBounds) {
    const Mesh c = make_cube(1.0);
    EXPECT_NEAR(surface_area(c), 6.0, 1e-12);
    EXPECT_NEAR(signed_volume(c), 1.0, 1e-12);

    const AABB box = bounding_box(c);
    EXPECT_EQ(box.min, Vec3(-0.5, -0.5, -0.5));
    EXPECT_EQ(box.max, Vec3(0.5, 0.5, 0.5));
    EXPECT_NEAR(box.diagonal(), std::sqrt(3.0), 1e-12);

    EXPECT_NEAR(norm(surface_centroid(c)), 0.0, 1e-12);
    EXPECT_NEAR(norm(volume_centroid(c)), 0.0, 1e-12);

    const BoundingSphere s = bounding_sphere(c);
    EXPECT_NEAR(s.radius, std::sqrt(3.0) / 2.0, 1e-9);
}

TEST(Geometry, VolumeIsTranslationInvariantAndSigned) {
    Mesh c = make_cube(2.0);
    for (Vec3& v : c.vertices()) {
        v += Vec3{10.0, -3.0, 7.5};
    }
    EXPECT_NEAR(signed_volume(c), 8.0, 1e-9);
    EXPECT_NEAR(surface_area(c), 24.0, 1e-9);
    const Vec3 centre = volume_centroid(c);
    EXPECT_NEAR(distance(centre, Vec3(10.0, -3.0, 7.5)), 0.0, 1e-9);

    for (Triangle& t : c.faces()) {
        std::swap(t[1], t[2]); // flip orientation inwards
    }
    EXPECT_NEAR(signed_volume(c), -8.0, 1e-9);
}

TEST(Geometry, CubeFaceNormalsAreAxisAligned) {
    const Mesh c = make_cube();
    for (const Vec3& n : face_normals(c)) {
        const double ax = std::abs(n.x), ay = std::abs(n.y), az = std::abs(n.z);
        EXPECT_NEAR(ax + ay + az, 1.0, 1e-12); // exactly one non-zero unit component
        EXPECT_NEAR(dot(n, n), 1.0, 1e-12);
    }
}

TEST(Geometry, IcosphereAreaAndVolumeConvergeToSphere) {
    const double r = 1.5;
    const double true_area = 4.0 * kPi * r * r;
    const double true_volume = 4.0 / 3.0 * kPi * r * r * r;
    double prev_area_err = 1.0, prev_vol_err = 1.0;
    for (unsigned level = 1; level <= 5; ++level) {
        const Mesh s = make_icosphere(r, level);
        const double area_err = std::abs(surface_area(s) - true_area) / true_area;
        const double vol_err = std::abs(signed_volume(s) - true_volume) / true_volume;
        EXPECT_LT(area_err, prev_area_err) << "level " << level;
        EXPECT_LT(vol_err, prev_vol_err) << "level " << level;
        prev_area_err = area_err;
        prev_vol_err = vol_err;
    }
    // Inscribed polyhedra underestimate; at level 5 (20480 faces) we are close.
    EXPECT_LT(prev_area_err, 2e-3);
    EXPECT_LT(prev_vol_err, 2e-3);
}

TEST(Geometry, SphereVertexNormalsAreRadial) {
    const Mesh s = make_icosphere(2.0, 3);
    const auto normals = vertex_normals(s);
    for (Index v = 0; v < s.num_vertices(); ++v) {
        EXPECT_GT(dot(normals[v], normalized(s.vertex(v))), 0.999);
    }
}

TEST(Geometry, BoundingSphereContainsAllVertices) {
    Mesh s = make_icosphere(1.0, 3);
    perturb_vertices(s, 0.05, 7);
    for (Vec3& v : s.vertices()) {
        v.x *= 2.0; // ellipsoid, so the first guess is not already optimal
    }
    const BoundingSphere bs = bounding_sphere(s);
    for (const Vec3& v : s.vertices()) {
        ASSERT_LE(distance(v, bs.center), bs.radius);
    }
    const AABB box = bounding_box(s);
    EXPECT_LT(bs.radius, 1.2 * 0.5 * box.diagonal()); // not grossly oversized
}

TEST(Geometry, ClosestPointOnTriangleRegions) {
    const Vec3 a{0, 0, 0}, b{1, 0, 0}, c{0, 1, 0};
    const Vec3 inside = closest_point_on_triangle({0.2, 0.2, 3.0}, a, b, c); // face interior
    EXPECT_NEAR(distance(inside, Vec3(0.2, 0.2, 0.0)), 0.0, 1e-12);
    EXPECT_EQ(closest_point_on_triangle({-1, -1, 0}, a, b, c), a);             // vertex
    EXPECT_EQ(closest_point_on_triangle({2, -0.5, 0}, a, b, c), b);            // vertex
    const Vec3 on_edge = closest_point_on_triangle({0.5, -2.0, 1.0}, a, b, c); // edge ab
    EXPECT_NEAR(distance(on_edge, Vec3(0.5, 0, 0)), 0.0, 1e-12);
    const Vec3 on_hyp = closest_point_on_triangle({1, 1, 0}, a, b, c); // edge bc
    EXPECT_NEAR(distance(on_hyp, Vec3(0.5, 0.5, 0)), 0.0, 1e-12);
}

TEST(Geometry, HausdorffDistance) {
    const Mesh c = make_cube();
    EXPECT_NEAR(hausdorff_distance(c, c), 0.0, 1e-12);
    Mesh shifted = c;
    for (Vec3& v : shifted.vertices()) {
        v.x += 0.25;
    }
    EXPECT_NEAR(hausdorff_distance(c, shifted), 0.25, 1e-12);
}
