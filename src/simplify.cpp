#include "meshkit/simplify.hpp"

#include "meshkit/error.hpp"
#include "meshkit/topology.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iterator>
#include <queue>
#include <string>
#include <utility>
#include <vector>

namespace meshkit {
namespace {

/// Symmetric 4x4 matrix K = p p^T for a plane p = (a, b, c, d), stored as its
/// 10 unique coefficients. The error of point v is v^T K v with v = (x, y, z, 1),
/// i.e. the squared distance to the plane; sums of quadrics add the errors.
struct Quadric {
    double a2 = 0, ab = 0, ac = 0, ad = 0, b2 = 0, bc = 0, bd = 0, c2 = 0, cd = 0, d2 = 0;

    static Quadric plane(const Vec3& n, double d, double weight) {
        Quadric q;
        q.a2 = weight * n.x * n.x;
        q.ab = weight * n.x * n.y;
        q.ac = weight * n.x * n.z;
        q.ad = weight * n.x * d;
        q.b2 = weight * n.y * n.y;
        q.bc = weight * n.y * n.z;
        q.bd = weight * n.y * d;
        q.c2 = weight * n.z * n.z;
        q.cd = weight * n.z * d;
        q.d2 = weight * d * d;
        return q;
    }

    Quadric& operator+=(const Quadric& o) {
        a2 += o.a2;
        ab += o.ab;
        ac += o.ac;
        ad += o.ad;
        b2 += o.b2;
        bc += o.bc;
        bd += o.bd;
        c2 += o.c2;
        cd += o.cd;
        d2 += o.d2;
        return *this;
    }

    double error(const Vec3& v) const {
        const double x = v.x, y = v.y, z = v.z;
        return a2 * x * x + 2 * ab * x * y + 2 * ac * x * z + 2 * ad * x + b2 * y * y +
               2 * bc * y * z + 2 * bd * y + c2 * z * z + 2 * cd * z + d2;
    }

    /// Minimiser of error(): solve A v = -b where A is the upper-left 3x3
    /// block and b the last column. Returns false if A is (near) singular,
    /// e.g. when all planes are parallel (flat region) or share a line.
    bool optimal(Vec3& out) const {
        const double det =
            a2 * (b2 * c2 - bc * bc) - ab * (ab * c2 - bc * ac) + ac * (ab * bc - b2 * ac);
        const double scale = a2 + b2 + c2;
        if (!(std::abs(det) > 1e-10 * scale * scale * scale) || scale <= 0.0) {
            return false;
        }
        // Cramer's rule with right-hand side -(ad, bd, cd).
        const double rx = -ad, ry = -bd, rz = -cd;
        const double dx =
            rx * (b2 * c2 - bc * bc) - ab * (ry * c2 - bc * rz) + ac * (ry * bc - b2 * rz);
        const double dy =
            a2 * (ry * c2 - bc * rz) - rx * (ab * c2 - bc * ac) + ac * (ab * rz - ry * ac);
        const double dz =
            a2 * (b2 * rz - ry * bc) - ab * (ab * rz - ry * ac) + rx * (ab * bc - b2 * ac);
        out = Vec3{dx / det, dy / det, dz / det};
        return std::isfinite(out.x) && std::isfinite(out.y) && std::isfinite(out.z);
    }
};

struct Candidate {
    double cost;
    Index v0, v1;
    std::uint32_t version0, version1;
    Vec3 target;
    bool operator>(const Candidate& o) const { return cost > o.cost; }
};

class Simplifier {
public:
    Simplifier(Mesh& mesh, const SimplifyOptions& opt) : mesh_(mesh), opt_(opt) {}

    SimplifyResult run() {
        SimplifyResult res;
        res.vertices_before = mesh_.num_vertices();
        res.faces_before = mesh_.num_faces();
        const std::size_t target = target_faces();

        init();
        while (alive_faces_ > target && !heap_.empty()) {
            const Candidate c = heap_.top();
            heap_.pop();
            // Lazy deletion: an entry is stale if either endpoint changed
            // (moved, gained a new quadric or was removed) after it was pushed.
            if (!vertex_alive_[c.v0] || !vertex_alive_[c.v1] || version_[c.v0] != c.version0 ||
                version_[c.v1] != c.version1) {
                continue;
            }
            if (c.cost > opt_.max_error) {
                break;
            }
            if (!can_collapse(c.v0, c.v1, c.target)) {
                ++res.rejected;
                continue;
            }
            collapse(c.v0, c.v1, c.target);
            ++res.collapses;
            res.max_cost = std::max(res.max_cost, c.cost);
        }
        compact();
        res.vertices_after = mesh_.num_vertices();
        res.faces_after = mesh_.num_faces();
        return res;
    }

private:
    std::size_t target_faces() const {
        if (opt_.target_faces > 0) {
            return opt_.target_faces;
        }
        if (!(opt_.target_ratio > 0.0 && opt_.target_ratio <= 1.0)) {
            throw MeshError("target ratio must be in (0, 1]");
        }
        return static_cast<std::size_t>(
            std::llround(opt_.target_ratio * static_cast<double>(mesh_.num_faces())));
    }

    void init() {
        const auto& F = mesh_.faces();
        const auto& P = mesh_.vertices();
        face_alive_.assign(F.size(), true);
        alive_faces_ = F.size();
        vertex_alive_.assign(P.size(), true);
        version_.assign(P.size(), 0);
        vf_.assign(P.size(), {});
        Q_.assign(P.size(), Quadric{});

        for (Index f = 0; f < F.size(); ++f) {
            const Triangle& t = F[f];
            const Vec3 area_vec = cross(P[t[1]] - P[t[0]], P[t[2]] - P[t[0]]) * 0.5;
            const double area = norm(area_vec);
            for (Index v : t) {
                vf_[v].push_back(f);
            }
            if (area <= 0.0) {
                continue;
            }
            const Vec3 n = area_vec / area;
            const Quadric q = Quadric::plane(n, -dot(n, P[t[0]]), area);
            for (Index v : t) {
                Q_[v] += q;
            }
        }
        if (opt_.preserve_boundary) {
            add_boundary_penalties();
        }
        // One heap entry per undirected edge (pushed from its first face).
        for (Index f = 0; f < F.size(); ++f) {
            for (int k = 0; k < 3; ++k) {
                const Index a = F[f][k];
                const Index b = F[f][(k + 1) % 3];
                if (a < b || edge_face_count(a, b) == 1) {
                    push_candidate(a, b);
                }
            }
        }
    }

    void add_boundary_penalties() {
        // A plane through each boundary edge, perpendicular to its face, with a
        // large weight: moving a border vertex off the border becomes costly.
        const auto& F = mesh_.faces();
        const auto& P = mesh_.vertices();
        for (Index f = 0; f < F.size(); ++f) {
            const Triangle& t = F[f];
            const Vec3 fn = normalized(cross(P[t[1]] - P[t[0]], P[t[2]] - P[t[0]]));
            for (int k = 0; k < 3; ++k) {
                const Index a = t[k];
                const Index b = t[(k + 1) % 3];
                if (edge_face_count(a, b) != 1) {
                    continue;
                }
                const Vec3 e = P[b] - P[a];
                const Vec3 n = normalized(cross(e, fn));
                const Quadric q = Quadric::plane(n, -dot(n, P[a]), 1000.0 * squared_norm(e));
                Q_[a] += q;
                Q_[b] += q;
            }
        }
    }

    bool face_has(Index f, Index v) const {
        const Triangle& t = mesh_.faces()[f];
        return t[0] == v || t[1] == v || t[2] == v;
    }

    std::size_t edge_face_count(Index a, Index b) const {
        std::size_t n = 0;
        for (Index f : vf_[a]) {
            n += (face_alive_[f] && face_has(f, b)) ? 1 : 0;
        }
        return n;
    }

    std::vector<Index> neighbors(Index v) const {
        std::vector<Index> out;
        for (Index f : vf_[v]) {
            if (!face_alive_[f]) {
                continue;
            }
            for (Index w : mesh_.faces()[f]) {
                if (w != v) {
                    out.push_back(w);
                }
            }
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    }

    bool is_boundary_vertex(Index v) const {
        for (Index w : neighbors(v)) {
            if (edge_face_count(v, w) == 1) {
                return true;
            }
        }
        return false;
    }

    void push_candidate(Index a, Index b) {
        Quadric q = Q_[a];
        q += Q_[b];
        const Vec3& pa = mesh_.vertices()[a];
        const Vec3& pb = mesh_.vertices()[b];
        const Vec3 mid = (pa + pb) * 0.5;

        Vec3 best = mid;
        double best_cost = q.error(mid);
        Vec3 opt;
        // Accept the optimum only near the edge; a far-away minimiser of a
        // nearly singular system is numerically meaningless.
        if (q.optimal(opt) && distance(opt, mid) <= 2.0 * distance(pa, pb)) {
            best = opt;
            best_cost = q.error(opt);
        } else {
            for (const Vec3& p : {pa, pb}) {
                const double c = q.error(p);
                if (c < best_cost) {
                    best_cost = c;
                    best = p;
                }
            }
        }
        heap_.push(Candidate{std::max(best_cost, 0.0), a, b, version_[a], version_[b], best});
    }

    bool can_collapse(Index v0, Index v1, const Vec3& target) const {
        const auto& F = mesh_.faces();
        const auto& P = mesh_.vertices();

        // Faces on the edge and the vertices opposite to it.
        std::vector<Index> opposite;
        for (Index f : vf_[v0]) {
            if (face_alive_[f] && face_has(f, v1)) {
                for (Index w : F[f]) {
                    if (w != v0 && w != v1) {
                        opposite.push_back(w);
                    }
                }
            }
        }
        if (opposite.empty()) {
            return false; // the edge no longer exists
        }

        // Link condition: common neighbours must be exactly the opposite vertices.
        const std::vector<Index> n0 = neighbors(v0);
        const std::vector<Index> n1 = neighbors(v1);
        std::vector<Index> common;
        std::set_intersection(n0.begin(), n0.end(), n1.begin(), n1.end(),
                              std::back_inserter(common));
        std::sort(opposite.begin(), opposite.end());
        if (common != opposite) {
            return false;
        }
        // An interior edge between two border vertices would pinch the surface.
        if (opposite.size() == 2 && is_boundary_vertex(v0) && is_boundary_vertex(v1)) {
            return false;
        }

        // Fold-over / duplicate-face checks on every face that survives.
        for (Index src : {v0, v1}) {
            for (Index f : vf_[src]) {
                if (!face_alive_[f] || (face_has(f, v0) && face_has(f, v1))) {
                    continue;
                }
                const Triangle& t = F[f];
                Vec3 before[3], after[3];
                for (int k = 0; k < 3; ++k) {
                    before[k] = P[t[k]];
                    after[k] = (t[k] == src) ? target : P[t[k]];
                }
                const Vec3 n_old = cross(before[1] - before[0], before[2] - before[0]);
                const Vec3 n_new = cross(after[1] - after[0], after[2] - after[0]);
                const double len_new = norm(n_new);
                if (len_new <= 1e-12 * squared_norm(before[1] - before[0]) + 1e-300) {
                    return false; // would become degenerate
                }
                if (dot(n_old, n_new) < opt_.min_normal_dot * norm(n_old) * len_new) {
                    return false; // would flip
                }
                if (src == v1) {
                    // (v1, x, y) becomes (v0, x, y): v0 must not already have it.
                    Index x = kInvalidIndex, y = kInvalidIndex;
                    for (Index w : t) {
                        if (w != v1) {
                            (x == kInvalidIndex ? x : y) = w;
                        }
                    }
                    for (Index g : vf_[v0]) {
                        if (face_alive_[g] && face_has(g, x) && face_has(g, y)) {
                            return false;
                        }
                    }
                }
            }
        }
        return true;
    }

    void collapse(Index v0, Index v1, const Vec3& target) {
        auto& F = mesh_.faces();
        mesh_.vertices()[v0] = target;
        for (Index f : vf_[v1]) {
            if (!face_alive_[f]) {
                continue;
            }
            if (face_has(f, v0)) {
                face_alive_[f] = false;
                --alive_faces_;
            } else {
                for (Index& w : F[f]) {
                    if (w == v1) {
                        w = v0;
                    }
                }
                vf_[v0].push_back(f);
            }
        }
        vertex_alive_[v1] = false;
        vf_[v1].clear();
        auto& list = vf_[v0];
        list.erase(
            std::remove_if(list.begin(), list.end(), [this](Index f) { return !face_alive_[f]; }),
            list.end());
        Q_[v0] += Q_[v1];
        ++version_[v0];
        ++version_[v1];
        for (Index w : neighbors(v0)) {
            push_candidate(v0, w);
        }
    }

    void compact() {
        std::vector<Triangle> kept;
        kept.reserve(alive_faces_);
        for (Index f = 0; f < mesh_.num_faces(); ++f) {
            if (face_alive_[f]) {
                kept.push_back(mesh_.faces()[f]);
            }
        }
        mesh_.faces() = std::move(kept);
        mesh_.remove_unreferenced_vertices();
    }

    Mesh& mesh_;
    const SimplifyOptions& opt_;
    std::vector<bool> face_alive_;
    std::vector<bool> vertex_alive_;
    std::vector<std::uint32_t> version_;
    std::vector<std::vector<Index>> vf_; ///< vertex -> incident faces (may hold dead ones)
    std::vector<Quadric> Q_;
    std::size_t alive_faces_ = 0;
    std::priority_queue<Candidate, std::vector<Candidate>, std::greater<Candidate>> heap_;
};

} // namespace

SimplifyResult simplify(Mesh& mesh, const SimplifyOptions& options) {
    mesh.validate();
    mesh.remove_degenerate_faces();
    const TopologyReport topo = analyze_topology(mesh);
    if (!topo.edge_manifold()) {
        throw TopologyError("simplify requires an edge-manifold mesh (" +
                            std::to_string(topo.non_manifold_edges) + " non-manifold edges)");
    }
    return Simplifier(mesh, options).run();
}

} // namespace meshkit
