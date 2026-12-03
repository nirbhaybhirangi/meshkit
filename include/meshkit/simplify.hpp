#pragma once

#include "meshkit/mesh.hpp"

#include <cstddef>
#include <limits>

namespace meshkit {

struct SimplifyOptions {
    /// Stop when the face count is <= target_faces. If 0, target_ratio is used.
    std::size_t target_faces = 0;
    /// Fraction of the input faces to keep (0, 1], used when target_faces == 0.
    double target_ratio = 0.5;
    /// Stop early once the cheapest collapse costs more than this.
    double max_error = std::numeric_limits<double>::infinity();
    /// Add penalty planes along boundary edges so open borders keep their shape.
    bool preserve_boundary = true;
    /// Reject a collapse if any affected face normal turns by more than 90
    /// degrees (dot(old, new) < min_normal_dot), which would fold the surface.
    double min_normal_dot = 0.0;
};

struct SimplifyResult {
    std::size_t vertices_before = 0;
    std::size_t faces_before = 0;
    std::size_t vertices_after = 0;
    std::size_t faces_after = 0;
    std::size_t collapses = 0;
    std::size_t rejected = 0; ///< collapses refused by link, fold or flip checks
    double max_cost = 0.0;    ///< largest quadric error of an applied collapse
};

/// Quadric Error Metric simplification (Garland & Heckbert, SIGGRAPH 1997).
///
/// Each vertex carries a quadric Q (4x4 symmetric) that sums the squared
/// distances to the planes of its original faces (area weighted). Collapsing
/// edge (v0, v1) costs v^T (Q0 + Q1) v at the best position v, which solves
/// a 3x3 linear system; if the system is singular the best of the endpoints
/// and the midpoint is used. Edges sit in a min-heap; stale entries are
/// skipped lazily using per-vertex version counters.
///
/// A collapse is applied only if it keeps the mesh manifold (link condition:
/// the endpoints share exactly the neighbours opposite the edge) and does not
/// flip or degenerate any surrounding face. The input must be edge-manifold.
SimplifyResult simplify(Mesh& mesh, const SimplifyOptions& options = {});

} // namespace meshkit
