#include "meshkit/smoothing.hpp"

#include "meshkit/error.hpp"
#include "meshkit/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace meshkit {
namespace {

/// Vertex adjacency in compressed sparse row form: the neighbours of v are
/// neighbors[offsets[v] .. offsets[v + 1]), sorted ascending.
struct Adjacency {
    std::vector<std::size_t> offsets;
    std::vector<Index> neighbors;
    std::vector<bool> boundary; ///< vertex lies on an edge with only one face

    std::size_t slot(Index v, Index w) const {
        const auto first = neighbors.begin() + static_cast<std::ptrdiff_t>(offsets[v]);
        const auto last = neighbors.begin() + static_cast<std::ptrdiff_t>(offsets[v + 1]);
        return static_cast<std::size_t>(std::lower_bound(first, last, w) - neighbors.begin());
    }
};

Adjacency build_adjacency(const Mesh& mesh) {
    const std::size_t nv = mesh.num_vertices();
    // Every face edge in both directions, encoded as (from << 32) | to.
    std::vector<std::uint64_t> directed;
    directed.reserve(6 * mesh.num_faces());
    for (const Triangle& t : mesh.faces()) {
        for (int k = 0; k < 3; ++k) {
            const std::uint64_t a = t[k];
            const std::uint64_t b = t[(k + 1) % 3];
            directed.push_back((a << 32) | b);
            directed.push_back((b << 32) | a);
        }
    }
    std::sort(directed.begin(), directed.end());

    Adjacency adj;
    adj.offsets.assign(nv + 1, 0);
    adj.boundary.assign(nv, false);
    adj.neighbors.reserve(directed.size() / 2);
    for (std::size_t i = 0; i < directed.size();) {
        std::size_t j = i;
        while (j < directed.size() && directed[j] == directed[i]) {
            ++j;
        }
        const Index from = static_cast<Index>(directed[i] >> 32);
        const Index to = static_cast<Index>(directed[i] & 0xFFFFFFFFu);
        adj.neighbors.push_back(to);
        ++adj.offsets[from + 1];
        if (j - i == 1) { // edge used by a single face
            adj.boundary[from] = adj.boundary[to] = true;
        }
        i = j;
    }
    for (std::size_t v = 0; v < nv; ++v) {
        adj.offsets[v + 1] += adj.offsets[v];
    }
    return adj;
}

double cotangent(const Vec3& a, const Vec3& b) {
    // cot of the angle between a and b = cos / sin = (a.b) / |a x b|.
    const double s = norm(cross(a, b));
    return s > 1e-300 ? dot(a, b) / s : 0.0;
}

void compute_weights(const Mesh& mesh, const Adjacency& adj, LaplacianWeights kind,
                     std::vector<double>& w) {
    if (kind == LaplacianWeights::Uniform) {
        w.assign(adj.neighbors.size(), 1.0);
        return;
    }
    w.assign(adj.neighbors.size(), 0.0);
    const auto& P = mesh.vertices();
    for (const Triangle& t : mesh.faces()) {
        for (int k = 0; k < 3; ++k) {
            // The angle at corner k is opposite edge (i, j).
            const Index i = t[(k + 1) % 3];
            const Index j = t[(k + 2) % 3];
            const double half_cot = 0.5 * cotangent(P[i] - P[t[k]], P[j] - P[t[k]]);
            w[adj.slot(i, j)] += half_cot;
            w[adj.slot(j, i)] += half_cot;
        }
    }
}

/// One explicit step p_i += factor * (weighted mean of neighbours - p_i),
/// computed from the old positions for every vertex (Jacobi style).
void laplacian_step(Mesh& mesh, const Adjacency& adj, const std::vector<double>& w, double factor,
                    bool fix_boundary, std::vector<Vec3>& scratch) {
    auto& P = mesh.vertices();
    scratch = P;
    for (std::size_t v = 0; v < P.size(); ++v) {
        if (fix_boundary && adj.boundary[v]) {
            continue;
        }
        Vec3 sum;
        double total = 0.0;
        double magnitude = 0.0;
        for (std::size_t s = adj.offsets[v]; s < adj.offsets[v + 1]; ++s) {
            sum += scratch[adj.neighbors[s]] * w[s];
            total += w[s];
            magnitude += std::abs(w[s]);
        }
        if (total <= 1e-3 * magnitude || total <= 1e-300) {
            // Cotangent weights can be negative for obtuse triangles; if they
            // nearly cancel, the weighted mean is unstable, so fall back to
            // the uniform average for this vertex.
            sum = Vec3{};
            total = 0.0;
            for (std::size_t s = adj.offsets[v]; s < adj.offsets[v + 1]; ++s) {
                sum += scratch[adj.neighbors[s]];
                total += 1.0;
            }
            if (total == 0.0) {
                continue; // isolated vertex
            }
        }
        P[v] = scratch[v] + (sum / total - scratch[v]) * factor;
    }
}

} // namespace

void smooth(Mesh& mesh, const SmoothOptions& opt) {
    mesh.validate();
    if (opt.method == SmoothMethod::Taubin && !(opt.mu < -opt.lambda)) {
        throw MeshError("Taubin smoothing requires mu < -lambda (e.g. lambda 0.5, mu -0.53)");
    }
    if (!(opt.lambda > 0.0 && opt.lambda <= 1.0)) {
        throw MeshError("lambda must be in (0, 1]");
    }
    const Adjacency adj = build_adjacency(mesh);
    std::vector<double> w;
    std::vector<Vec3> scratch;
    const bool cot = opt.weights == LaplacianWeights::Cotangent;
    if (!cot) {
        compute_weights(mesh, adj, opt.weights, w); // constant, compute once
    }
    for (unsigned it = 0; it < opt.iterations; ++it) {
        if (cot) {
            compute_weights(mesh, adj, opt.weights, w);
        }
        laplacian_step(mesh, adj, w, opt.lambda, opt.fix_boundary, scratch);
        if (opt.method == SmoothMethod::Taubin) {
            if (cot) {
                compute_weights(mesh, adj, opt.weights, w);
            }
            laplacian_step(mesh, adj, w, opt.mu, opt.fix_boundary, scratch);
        }
    }
}

double laplacian_roughness(const Mesh& mesh) {
    mesh.validate();
    const Adjacency adj = build_adjacency(mesh);
    const auto& P = mesh.vertices();
    double sum = 0.0;
    std::size_t count = 0;
    for (std::size_t v = 0; v < P.size(); ++v) {
        const std::size_t deg = adj.offsets[v + 1] - adj.offsets[v];
        if (deg == 0 || adj.boundary[v]) {
            continue;
        }
        Vec3 avg;
        for (std::size_t s = adj.offsets[v]; s < adj.offsets[v + 1]; ++s) {
            avg += P[adj.neighbors[s]];
        }
        sum += norm(avg / static_cast<double>(deg) - P[v]);
        ++count;
    }
    const double h = mean_edge_length(mesh);
    return (count > 0 && h > 0.0) ? sum / static_cast<double>(count) / h : 0.0;
}

} // namespace meshkit
