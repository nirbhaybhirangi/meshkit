#pragma once

#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

namespace meshkit {

/// Disjoint-set forest with path compression and union by rank.
/// Both together give amortised O(alpha(n)) per operation, where alpha is the
/// inverse Ackermann function (< 5 for any practical n).
class UnionFind {
public:
    explicit UnionFind(std::size_t n) : parent_(n), rank_(n, 0), sets_(n) {
        std::iota(parent_.begin(), parent_.end(), std::size_t{0});
    }

    std::size_t size() const noexcept { return parent_.size(); }

    /// Number of disjoint sets (every element starts in its own set).
    std::size_t count() const noexcept { return sets_; }

    /// Representative of x's set. Two passes: find the root, then point every
    /// node on the path directly at it (full path compression).
    std::size_t find(std::size_t x) {
        std::size_t root = x;
        while (parent_[root] != root) {
            root = parent_[root];
        }
        while (parent_[x] != root) {
            const std::size_t up = parent_[x];
            parent_[x] = root;
            x = up;
        }
        return root;
    }

    /// Merges the sets of a and b. Returns false if they were already joined.
    bool unite(std::size_t a, std::size_t b) {
        std::size_t ra = find(a);
        std::size_t rb = find(b);
        if (ra == rb) {
            return false;
        }
        // Union by rank: hang the shallower tree below the deeper one so the
        // height stays O(log n) even before compression kicks in.
        if (rank_[ra] < rank_[rb]) {
            std::swap(ra, rb);
        }
        parent_[rb] = ra;
        if (rank_[ra] == rank_[rb]) {
            ++rank_[ra];
        }
        --sets_;
        return true;
    }

    bool connected(std::size_t a, std::size_t b) { return find(a) == find(b); }

private:
    std::vector<std::size_t> parent_;
    std::vector<std::uint8_t> rank_; // rank <= log2(n) < 64
    std::size_t sets_;
};

} // namespace meshkit
