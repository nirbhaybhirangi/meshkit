#include "meshkit/geometry.hpp"

#include <algorithm>
#include <cmath>

namespace meshkit {

Vec3 face_area_vector(const Mesh& mesh, Index f) {
    const Triangle& t = mesh.face(f);
    const Vec3& a = mesh.vertex(t[0]);
    return cross(mesh.vertex(t[1]) - a, mesh.vertex(t[2]) - a) * 0.5;
}

double face_area(const Mesh& mesh, Index f) {
    return norm(face_area_vector(mesh, f));
}

Vec3 face_normal(const Mesh& mesh, Index f) {
    return normalized(face_area_vector(mesh, f));
}

std::vector<Vec3> face_normals(const Mesh& mesh) {
    std::vector<Vec3> normals(mesh.num_faces());
    for (Index f = 0; f < mesh.num_faces(); ++f) {
        normals[f] = face_normal(mesh, f);
    }
    return normals;
}

std::vector<Vec3> vertex_normals(const Mesh& mesh) {
    // The un-normalised area vector already has length = area, so summing it
    // weights every face by its area.
    std::vector<Vec3> normals(mesh.num_vertices());
    for (Index f = 0; f < mesh.num_faces(); ++f) {
        const Vec3 n = face_area_vector(mesh, f);
        for (Index v : mesh.face(f)) {
            normals[v] += n;
        }
    }
    for (Vec3& n : normals) {
        n = normalized(n);
    }
    return normals;
}

double surface_area(const Mesh& mesh) {
    double area = 0.0;
    for (Index f = 0; f < mesh.num_faces(); ++f) {
        area += face_area(mesh, f);
    }
    return area;
}

double signed_volume(const Mesh& mesh) {
    double six_volume = 0.0;
    for (const Triangle& t : mesh.faces()) {
        six_volume += dot(mesh.vertex(t[0]), cross(mesh.vertex(t[1]), mesh.vertex(t[2])));
    }
    return six_volume / 6.0;
}

Vec3 vertex_centroid(const Mesh& mesh) {
    Vec3 sum;
    for (const Vec3& v : mesh.vertices()) {
        sum += v;
    }
    return mesh.num_vertices() > 0 ? sum / static_cast<double>(mesh.num_vertices()) : sum;
}

Vec3 surface_centroid(const Mesh& mesh) {
    Vec3 weighted;
    double total = 0.0;
    for (Index f = 0; f < mesh.num_faces(); ++f) {
        const Triangle& t = mesh.face(f);
        const double a = face_area(mesh, f);
        weighted += (mesh.vertex(t[0]) + mesh.vertex(t[1]) + mesh.vertex(t[2])) * (a / 3.0);
        total += a;
    }
    return total > 0.0 ? weighted / total : vertex_centroid(mesh);
}

Vec3 volume_centroid(const Mesh& mesh) {
    // Decompose the solid into tetrahedra (origin, a, b, c); each has centroid
    // (a + b + c) / 4 and signed volume a . (b x c) / 6.
    Vec3 weighted;
    double total = 0.0;
    for (const Triangle& t : mesh.faces()) {
        const Vec3& a = mesh.vertex(t[0]);
        const Vec3& b = mesh.vertex(t[1]);
        const Vec3& c = mesh.vertex(t[2]);
        const double v = dot(a, cross(b, c)) / 6.0;
        weighted += (a + b + c) * (v / 4.0);
        total += v;
    }
    if (std::abs(total) < 1e-15) {
        return surface_centroid(mesh);
    }
    return weighted / total;
}

AABB bounding_box(const Mesh& mesh) {
    AABB box;
    for (const Vec3& v : mesh.vertices()) {
        box.expand(v);
    }
    return box;
}

BoundingSphere bounding_sphere(const Mesh& mesh) {
    const auto& pts = mesh.vertices();
    BoundingSphere s;
    if (pts.empty()) {
        return s;
    }
    auto farthest_from = [&pts](const Vec3& p) {
        std::size_t best = 0;
        double best_d = -1.0;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            const double d = squared_norm(pts[i] - p);
            if (d > best_d) {
                best_d = d;
                best = i;
            }
        }
        return pts[best];
    };
    // Ritter (1990): start from an approximately diametral pair, then grow the
    // sphere just enough to include each point that lies outside it.
    const Vec3 y = farthest_from(pts[0]);
    const Vec3 z = farthest_from(y);
    s.center = (y + z) * 0.5;
    s.radius = 0.5 * distance(y, z);
    for (const Vec3& p : pts) {
        const double d = distance(p, s.center);
        if (d > s.radius) {
            const double new_radius = 0.5 * (s.radius + d);
            s.center += (p - s.center) * ((new_radius - s.radius) / d);
            s.radius = new_radius;
        }
    }
    s.radius *= 1.0 + 1e-12; // absorb rounding so every vertex is inside
    return s;
}

double mean_edge_length(const Mesh& mesh) {
    // Each interior edge is counted twice (once per face); for a mean this is
    // a negligible bias and avoids building an edge set.
    double sum = 0.0;
    std::size_t count = 0;
    for (const Triangle& t : mesh.faces()) {
        for (int k = 0; k < 3; ++k) {
            sum += distance(mesh.vertex(t[k]), mesh.vertex(t[(k + 1) % 3]));
            ++count;
        }
    }
    return count > 0 ? sum / static_cast<double>(count) : 0.0;
}

Vec3 closest_point_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    // Ericson, "Real-Time Collision Detection", section 5.1.5: test the Voronoi
    // regions of the vertices, then the edges, then the face interior.
    const Vec3 ab = b - a;
    const Vec3 ac = c - a;
    const Vec3 ap = p - a;
    const double d1 = dot(ab, ap);
    const double d2 = dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) {
        return a;
    }
    const Vec3 bp = p - b;
    const double d3 = dot(ab, bp);
    const double d4 = dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) {
        return b;
    }
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        return a + ab * (d1 / (d1 - d3));
    }
    const Vec3 cp = p - c;
    const double d5 = dot(ab, cp);
    const double d6 = dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) {
        return c;
    }
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        return a + ac * (d2 / (d2 - d6));
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    const double denom = 1.0 / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

double max_distance_to_surface(const std::vector<Vec3>& points, const Mesh& target) {
    double worst = 0.0;
    for (const Vec3& p : points) {
        double best = std::numeric_limits<double>::infinity();
        for (const Triangle& t : target.faces()) {
            const Vec3 q = closest_point_on_triangle(p, target.vertex(t[0]), target.vertex(t[1]),
                                                     target.vertex(t[2]));
            best = std::min(best, squared_norm(p - q));
        }
        worst = std::max(worst, best);
    }
    return std::sqrt(worst);
}

double hausdorff_distance(const Mesh& a, const Mesh& b) {
    return std::max(max_distance_to_surface(a.vertices(), b),
                    max_distance_to_surface(b.vertices(), a));
}

} // namespace meshkit
