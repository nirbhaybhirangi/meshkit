#include "meshkit/weld.hpp"

#include "meshkit/error.hpp"
#include "meshkit/spatial_hash.hpp"

#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace meshkit {

WeldResult weld_vertices(Mesh& mesh, double epsilon) {
    if (!(epsilon > 0.0) || !std::isfinite(epsilon)) {
        throw MeshError("weld epsilon must be a positive finite number");
    }
    mesh.validate();
    const auto& in = mesh.vertices();
    const double eps2 = epsilon * epsilon;

    SpatialHashGrid grid(epsilon);
    std::vector<Vec3> kept;
    kept.reserve(in.size());
    std::vector<Index> remap(in.size());

    for (std::size_t i = 0; i < in.size(); ++i) {
        const Vec3& p = in[i];
        Index best = kInvalidIndex;
        double best_d2 = std::numeric_limits<double>::infinity();
        grid.for_each_candidate(p, [&](Index rep) {
            const double d2 = squared_norm(kept[rep] - p);
            if (d2 <= eps2 && d2 < best_d2) {
                best_d2 = d2;
                best = rep;
            }
        });
        if (best == kInvalidIndex) {
            best = static_cast<Index>(kept.size());
            kept.push_back(p);
            grid.insert(best, p);
        }
        remap[i] = best;
    }

    WeldResult result;
    result.merged_vertices = in.size() - kept.size();
    for (Triangle& t : mesh.faces()) {
        for (Index& v : t) {
            v = remap[v];
        }
    }
    mesh.vertices() = std::move(kept);
    result.removed_faces = mesh.remove_degenerate_faces();
    return result;
}

} // namespace meshkit
