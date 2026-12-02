#pragma once

#include "meshkit/mesh.hpp"

#include <limits>
#include <vector>

namespace meshkit {

/// Axis-aligned bounding box. A default-constructed box is empty (min > max).
struct AABB {
    Vec3 min{std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::infinity()};
    Vec3 max{-std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
             -std::numeric_limits<double>::infinity()};

    bool empty() const { return min.x > max.x; }
    void expand(const Vec3& p) {
        min = component_min(min, p);
        max = component_max(max, p);
    }
    Vec3 center() const { return (min + max) * 0.5; }
    Vec3 extent() const { return max - min; }
    double diagonal() const { return empty() ? 0.0 : norm(max - min); }
    bool contains(const Vec3& p) const {
        return p.x >= min.x && p.y >= min.y && p.z >= min.z && p.x <= max.x && p.y <= max.y &&
               p.z <= max.z;
    }
};

struct BoundingSphere {
    Vec3 center;
    double radius = 0.0;
};

// --- per-element quantities -------------------------------------------------

/// Cross product of two edges divided by two: direction = face normal,
/// length = face area.
Vec3 face_area_vector(const Mesh& mesh, Index f);
double face_area(const Mesh& mesh, Index f);
/// Unit normal of face f (zero vector for a degenerate face).
Vec3 face_normal(const Mesh& mesh, Index f);
std::vector<Vec3> face_normals(const Mesh& mesh);
/// Unit vertex normals, each the area-weighted average of incident face normals.
std::vector<Vec3> vertex_normals(const Mesh& mesh);

// --- whole-mesh quantities ---------------------------------------------------

double surface_area(const Mesh& mesh);

/// Signed enclosed volume from the divergence theorem: the sum over faces of
/// the signed volumes of tetrahedra (origin, a, b, c) = a . (b x c) / 6.
/// Exact for closed meshes; positive when faces are oriented outwards.
double signed_volume(const Mesh& mesh);

/// Average of the vertex positions.
Vec3 vertex_centroid(const Mesh& mesh);
/// Area-weighted centroid of the surface.
Vec3 surface_centroid(const Mesh& mesh);
/// Centroid of the enclosed solid (closed meshes only); falls back to the
/// surface centroid when the volume is (near) zero.
Vec3 volume_centroid(const Mesh& mesh);

AABB bounding_box(const Mesh& mesh);

/// Ritter's approximate bounding sphere: two linear passes, contains every
/// vertex, typically within a few percent of the optimal radius.
BoundingSphere bounding_sphere(const Mesh& mesh);

double mean_edge_length(const Mesh& mesh);

// --- distance queries (brute force; intended for evaluation and tests) -------

Vec3 closest_point_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);

/// Largest distance from any of `points` to the surface of `target`.
/// O(points x faces).
double max_distance_to_surface(const std::vector<Vec3>& points, const Mesh& target);

/// Symmetric Hausdorff distance between two meshes, sampled at their
/// vertices: max(d(A.vertices, B), d(B.vertices, A)). O(V x F).
double hausdorff_distance(const Mesh& a, const Mesh& b);

} // namespace meshkit
