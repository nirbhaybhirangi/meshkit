#pragma once

#include "meshkit/mesh.hpp"

#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace meshkit {

/// Uniform grid stored in a hash map, so memory grows with the number of
/// occupied cells rather than with the bounding box. With cell size = r, all
/// points within distance r of a query lie in the 3x3x3 block of cells around
/// it, which makes radius queries O(1) on average.
class SpatialHashGrid {
public:
    explicit SpatialHashGrid(double cell_size) : inv_cell_(1.0 / cell_size) {}

    void insert(Index id, const Vec3& p) { cells_[cell_of(p)].push_back(id); }

    /// Calls visit(id) for every stored id in the 27 cells around p. The caller
    /// does the exact distance test.
    template <typename Visitor>
    void for_each_candidate(const Vec3& p, Visitor&& visit) const {
        const Cell c = cell_of(p);
        for (std::int64_t dx = -1; dx <= 1; ++dx) {
            for (std::int64_t dy = -1; dy <= 1; ++dy) {
                for (std::int64_t dz = -1; dz <= 1; ++dz) {
                    auto it = cells_.find(Cell{c.x + dx, c.y + dy, c.z + dz});
                    if (it == cells_.end()) {
                        continue;
                    }
                    for (Index id : it->second) {
                        visit(id);
                    }
                }
            }
        }
    }

    std::size_t occupied_cells() const noexcept { return cells_.size(); }

private:
    struct Cell {
        std::int64_t x, y, z;
        bool operator==(const Cell& o) const { return x == o.x && y == o.y && z == o.z; }
    };
    struct CellHash {
        std::size_t operator()(const Cell& c) const noexcept {
            // Large primes from Teschner et al., "Optimized Spatial Hashing
            // for Collision Detection of Deformable Objects" (2003).
            const std::uint64_t h = static_cast<std::uint64_t>(c.x) * 73856093ULL ^
                                    static_cast<std::uint64_t>(c.y) * 19349663ULL ^
                                    static_cast<std::uint64_t>(c.z) * 83492791ULL;
            return static_cast<std::size_t>(h);
        }
    };

    Cell cell_of(const Vec3& p) const {
        return Cell{static_cast<std::int64_t>(std::floor(p.x * inv_cell_)),
                    static_cast<std::int64_t>(std::floor(p.y * inv_cell_)),
                    static_cast<std::int64_t>(std::floor(p.z * inv_cell_))};
    }

    double inv_cell_;
    std::unordered_map<Cell, std::vector<Index>, CellHash> cells_;
};

} // namespace meshkit
