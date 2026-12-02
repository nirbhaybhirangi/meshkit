#include "meshkit/generators.hpp"

#include "meshkit/error.hpp"

#include <cmath>
#include <cstdint>
#include <random>
#include <unordered_map>
#include <utility>
#include <vector>

namespace meshkit {
namespace {

constexpr double kPi = 3.14159265358979323846;

} // namespace

Mesh make_cube(double size) {
    if (!(size > 0.0)) {
        throw MeshError("cube size must be positive");
    }
    Mesh m;
    m.reserve(8, 12);
    // Vertex i has coordinates given by its bits: x = bit 0, y = bit 1, z = bit 2.
    for (int i = 0; i < 8; ++i) {
        m.add_vertex({((i & 1) ? 0.5 : -0.5) * size, ((i & 2) ? 0.5 : -0.5) * size,
                      ((i & 4) ? 0.5 : -0.5) * size});
    }
    // Two counter-clockwise (outward-facing) triangles per side.
    const Triangle faces[12] = {
        {0, 2, 1}, {1, 2, 3}, // -z
        {4, 5, 6}, {5, 7, 6}, // +z
        {0, 1, 5}, {0, 5, 4}, // -y
        {2, 6, 7}, {2, 7, 3}, // +y
        {0, 4, 6}, {0, 6, 2}, // -x
        {1, 3, 7}, {1, 7, 5}, // +x
    };
    for (const Triangle& t : faces) {
        m.add_face(t[0], t[1], t[2]);
    }
    return m;
}

Mesh make_uv_sphere(double radius, unsigned slices, unsigned stacks) {
    if (!(radius > 0.0) || slices < 3 || stacks < 2) {
        throw MeshError("uv sphere needs radius > 0, slices >= 3 and stacks >= 2");
    }
    Mesh m;
    m.reserve(std::size_t{slices} * (stacks - 1) + 2, 2 * std::size_t{slices} * (stacks - 1));
    const Index north = m.add_vertex({0, 0, radius});
    for (unsigned i = 1; i < stacks; ++i) {
        const double theta = kPi * i / stacks;
        for (unsigned j = 0; j < slices; ++j) {
            const double phi = 2.0 * kPi * j / slices;
            m.add_vertex({radius * std::sin(theta) * std::cos(phi),
                          radius * std::sin(theta) * std::sin(phi), radius * std::cos(theta)});
        }
    }
    const Index south = m.add_vertex({0, 0, -radius});

    auto ring = [slices](unsigned i, unsigned j) { // i in [0, stacks-2]
        return static_cast<Index>(1 + i * slices + (j % slices));
    };
    for (unsigned j = 0; j < slices; ++j) {
        m.add_face(north, ring(0, j), ring(0, j + 1));
    }
    for (unsigned i = 0; i + 2 < stacks; ++i) {
        for (unsigned j = 0; j < slices; ++j) {
            m.add_face(ring(i, j), ring(i + 1, j), ring(i + 1, j + 1));
            m.add_face(ring(i, j), ring(i + 1, j + 1), ring(i, j + 1));
        }
    }
    for (unsigned j = 0; j < slices; ++j) {
        m.add_face(south, ring(stacks - 2, j + 1), ring(stacks - 2, j));
    }
    return m;
}

Mesh make_icosphere(double radius, unsigned level) {
    if (!(radius > 0.0)) {
        throw MeshError("icosphere radius must be positive");
    }
    if (level > 9) {
        throw MeshError("icosphere level must be <= 9 (5.2M faces)");
    }
    const double t = (1.0 + std::sqrt(5.0)) / 2.0;
    std::vector<Vec3> verts = {{-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0},
                               {0, -1, t}, {0, 1, t}, {0, -1, -t}, {0, 1, -t},
                               {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
    for (Vec3& v : verts) {
        v = normalized(v);
    }
    std::vector<Triangle> faces = {{0, 11, 5}, {0, 5, 1},  {0, 1, 7},   {0, 7, 10}, {0, 10, 11},
                                   {1, 5, 9},  {5, 11, 4}, {11, 10, 2}, {10, 7, 6}, {7, 1, 8},
                                   {3, 9, 4},  {3, 4, 2},  {3, 2, 6},   {3, 6, 8},  {3, 8, 9},
                                   {4, 9, 5},  {2, 4, 11}, {6, 2, 10},  {8, 6, 7},  {9, 8, 1}};

    for (unsigned l = 0; l < level; ++l) {
        // Each edge gets exactly one midpoint vertex, shared by its two faces.
        std::unordered_map<std::uint64_t, Index> midpoint;
        midpoint.reserve(faces.size() * 3 / 2);
        auto mid = [&](Index a, Index b) {
            const std::uint64_t key =
                a < b ? (std::uint64_t{a} << 32) | b : (std::uint64_t{b} << 32) | a;
            auto it = midpoint.find(key);
            if (it != midpoint.end()) {
                return it->second;
            }
            verts.push_back(normalized((verts[a] + verts[b]) * 0.5));
            const Index idx = static_cast<Index>(verts.size() - 1);
            midpoint.emplace(key, idx);
            return idx;
        };
        std::vector<Triangle> next;
        next.reserve(faces.size() * 4);
        for (const Triangle& f : faces) {
            const Index ab = mid(f[0], f[1]);
            const Index bc = mid(f[1], f[2]);
            const Index ca = mid(f[2], f[0]);
            next.push_back({f[0], ab, ca});
            next.push_back({f[1], bc, ab});
            next.push_back({f[2], ca, bc});
            next.push_back({ab, bc, ca});
        }
        faces.swap(next);
    }
    for (Vec3& v : verts) {
        v *= radius;
    }
    return Mesh(std::move(verts), std::move(faces));
}

Mesh make_torus(double major_radius, double minor_radius, unsigned major_segments,
                unsigned minor_segments) {
    if (!(minor_radius > 0.0) || !(major_radius > minor_radius) || major_segments < 3 ||
        minor_segments < 3) {
        throw MeshError("torus needs 0 < minor_radius < major_radius and >= 3 segments");
    }
    Mesh m;
    m.reserve(std::size_t{major_segments} * minor_segments,
              2 * std::size_t{major_segments} * minor_segments);
    for (unsigned i = 0; i < major_segments; ++i) {
        const double u = 2.0 * kPi * i / major_segments;
        for (unsigned j = 0; j < minor_segments; ++j) {
            const double v = 2.0 * kPi * j / minor_segments;
            const double ring = major_radius + minor_radius * std::cos(v);
            m.add_vertex({ring * std::cos(u), ring * std::sin(u), minor_radius * std::sin(v)});
        }
    }
    auto id = [&](unsigned i, unsigned j) {
        return static_cast<Index>((i % major_segments) * minor_segments + (j % minor_segments));
    };
    for (unsigned i = 0; i < major_segments; ++i) {
        for (unsigned j = 0; j < minor_segments; ++j) {
            m.add_face(id(i, j), id(i + 1, j), id(i + 1, j + 1));
            m.add_face(id(i, j), id(i + 1, j + 1), id(i, j + 1));
        }
    }
    return m;
}

Mesh make_grid(unsigned n, double size) {
    if (n < 1 || !(size > 0.0)) {
        throw MeshError("grid needs n >= 1 and size > 0");
    }
    Mesh m;
    const unsigned row = n + 1;
    m.reserve(std::size_t{row} * row, 2 * std::size_t{n} * n);
    for (unsigned y = 0; y <= n; ++y) {
        for (unsigned x = 0; x <= n; ++x) {
            m.add_vertex({size * x / n - 0.5 * size, size * y / n - 0.5 * size, 0.0});
        }
    }
    for (unsigned y = 0; y < n; ++y) {
        for (unsigned x = 0; x < n; ++x) {
            const Index a = y * row + x;
            const Index b = a + 1;
            const Index c = a + row;
            const Index d = c + 1;
            m.add_face(a, b, d); // counter-clockwise seen from +z
            m.add_face(a, d, c);
        }
    }
    return m;
}

void perturb_vertices(Mesh& mesh, double sigma, std::uint32_t seed) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> noise(0.0, sigma);
    for (Vec3& v : mesh.vertices()) {
        v += Vec3{noise(rng), noise(rng), noise(rng)};
    }
}

} // namespace meshkit
