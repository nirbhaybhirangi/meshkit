#include "meshkit/topology.hpp"

#include "meshkit/union_find.hpp"

#include <algorithm>
#include <cstdint>

namespace meshkit {
namespace {

/// One face's use of an undirected edge.
struct EdgeUse {
    std::uint64_t key; ///< (min vertex << 32) | max vertex
    Index face;
    std::uint8_t local; ///< the edge runs from corner `local` to corner `local + 1`
    bool forward;       ///< true if the face traverses it from min to max
};

std::vector<EdgeUse> sorted_edge_uses(const Mesh& mesh) {
    std::vector<EdgeUse> uses;
    uses.reserve(3 * mesh.num_faces());
    for (Index f = 0; f < mesh.num_faces(); ++f) {
        const Triangle& t = mesh.face(f);
        for (std::uint8_t k = 0; k < 3; ++k) {
            const Index a = t[k];
            const Index b = t[(k + 1) % 3];
            const Index lo = std::min(a, b);
            const Index hi = std::max(a, b);
            uses.push_back({(std::uint64_t{lo} << 32) | hi, f, k, a < b});
        }
    }
    std::sort(uses.begin(), uses.end(),
              [](const EdgeUse& x, const EdgeUse& y) { return x.key < y.key; });
    return uses;
}

/// Position (0..2) of vertex v inside face f.
std::size_t corner_of(const Mesh& mesh, Index f, Index v) {
    const Triangle& t = mesh.face(f);
    return t[0] == v ? 0 : (t[1] == v ? 1 : 2);
}

/// Everything analyze_topology needs, gathered in one pass over the sorted
/// edge list plus three union-find structures.
struct Scan {
    TopologyReport report;
    std::vector<Index> non_manifold_vertices;
};

Scan scan(const Mesh& mesh) {
    mesh.validate();
    Scan s;
    TopologyReport& r = s.report;
    const std::size_t nv = mesh.num_vertices();
    const std::size_t nf = mesh.num_faces();
    r.faces = nf;

    std::vector<bool> referenced(nv, false);
    for (const Triangle& t : mesh.faces()) {
        for (Index v : t) {
            referenced[v] = true;
        }
    }
    r.vertices = static_cast<std::size_t>(std::count(referenced.begin(), referenced.end(), true));
    r.isolated_vertices = nv - r.vertices;

    // Corners (face, vertex) that share a manifold edge belong to the same fan
    // around their vertex. A vertex is manifold iff all its corners end up in
    // one set.
    UnionFind corners(3 * nf);
    UnionFind boundary(nv);
    std::vector<bool> on_boundary(nv, false);
    std::vector<bool> touches_bad_edge(nv, false);

    const std::vector<EdgeUse> uses = sorted_edge_uses(mesh);
    for (std::size_t i = 0; i < uses.size();) {
        std::size_t j = i;
        while (j < uses.size() && uses[j].key == uses[i].key) {
            ++j;
        }
        const std::size_t n = j - i;
        const Index lo = static_cast<Index>(uses[i].key >> 32);
        const Index hi = static_cast<Index>(uses[i].key & 0xFFFFFFFFu);
        ++r.edges;
        if (n == 1) {
            ++r.boundary_edges;
            boundary.unite(lo, hi);
            on_boundary[lo] = on_boundary[hi] = true;
        } else if (n == 2) {
            if (uses[i].forward == uses[i + 1].forward) {
                ++r.inconsistent_edges;
            }
            for (Index v : {lo, hi}) {
                corners.unite(3 * std::size_t{uses[i].face} + corner_of(mesh, uses[i].face, v),
                              3 * std::size_t{uses[i + 1].face} +
                                  corner_of(mesh, uses[i + 1].face, v));
            }
        } else {
            ++r.non_manifold_edges;
            touches_bad_edge[lo] = touches_bad_edge[hi] = true;
        }
        i = j;
    }

    // Count fans per vertex: compare the fan root of every corner of v.
    std::vector<std::size_t> first_fan(nv, SIZE_MAX);
    std::vector<bool> multi_fan(nv, false);
    for (Index f = 0; f < nf; ++f) {
        for (std::size_t k = 0; k < 3; ++k) {
            const Index v = mesh.face(f)[k];
            const std::size_t root = corners.find(3 * std::size_t{f} + k);
            if (first_fan[v] == SIZE_MAX) {
                first_fan[v] = root;
            } else if (first_fan[v] != root) {
                multi_fan[v] = true;
            }
        }
    }
    for (Index v = 0; v < nv; ++v) {
        if (multi_fan[v] || touches_bad_edge[v]) {
            s.non_manifold_vertices.push_back(v);
        }
    }
    r.non_manifold_vertices = s.non_manifold_vertices.size();

    // Boundary loops = connected groups of boundary edges.
    std::vector<bool> loop_seen(nv, false);
    for (Index v = 0; v < nv; ++v) {
        if (on_boundary[v]) {
            const std::size_t root = boundary.find(v);
            if (!loop_seen[root]) {
                loop_seen[root] = true;
                ++r.boundary_loops;
            }
        }
    }

    r.components = connected_components(mesh).count;
    r.euler_characteristic =
        static_cast<long>(r.vertices) - static_cast<long>(r.edges) + static_cast<long>(r.faces);
    return s;
}

} // namespace

std::optional<long> TopologyReport::genus() const {
    if (!manifold() || !oriented() || faces == 0) {
        return std::nullopt;
    }
    // For each component: chi_i = 2 - 2 g_i - b_i. Summing over components
    // gives chi = 2C - 2G - B, so G = (2C - B - chi) / 2.
    const long twice = 2 * static_cast<long>(components) - static_cast<long>(boundary_loops) -
                       euler_characteristic;
    if (twice < 0 || twice % 2 != 0) {
        return std::nullopt;
    }
    return twice / 2;
}

TopologyReport analyze_topology(const Mesh& mesh) {
    return scan(mesh).report;
}

ComponentLabels connected_components(const Mesh& mesh) {
    mesh.validate();
    UnionFind uf(mesh.num_vertices());
    for (const Triangle& t : mesh.faces()) {
        uf.unite(t[0], t[1]);
        uf.unite(t[1], t[2]);
    }
    ComponentLabels labels;
    labels.face_component.resize(mesh.num_faces());
    std::vector<Index> id_of_root(mesh.num_vertices(), kInvalidIndex);
    for (Index f = 0; f < mesh.num_faces(); ++f) {
        const std::size_t root = uf.find(mesh.face(f)[0]);
        if (id_of_root[root] == kInvalidIndex) {
            id_of_root[root] = static_cast<Index>(labels.count++);
        }
        labels.face_component[f] = id_of_root[root];
    }
    return labels;
}

std::vector<Index> non_manifold_vertices(const Mesh& mesh) {
    return scan(mesh).non_manifold_vertices;
}

long euler_characteristic(const Mesh& mesh) {
    return scan(mesh).report.euler_characteristic;
}

bool is_watertight(const Mesh& mesh) {
    return scan(mesh).report.watertight();
}

} // namespace meshkit
