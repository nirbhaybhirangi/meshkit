#pragma once

#include "meshkit/mesh.hpp"

namespace meshkit {

enum class SmoothMethod {
    /// Repeated p <- p + lambda * L(p). Shrinks the mesh over many iterations.
    Laplacian,
    /// Taubin's lambda|mu filter: a shrinking step (lambda > 0) followed by an
    /// inflating step (mu < -lambda). Acts as a low-pass filter that removes
    /// noise without the volume loss of plain Laplacian smoothing.
    Taubin,
};

enum class LaplacianWeights {
    /// Every neighbour counts equally (the "umbrella" operator).
    Uniform,
    /// w_ij = (cot alpha_ij + cot beta_ij) / 2, the angles opposite edge ij.
    /// Approximates the Laplace-Beltrami operator, so smoothing depends on
    /// the surface shape rather than on how vertices are distributed.
    /// Weights can be negative for obtuse triangles; they are used as is, and
    /// a vertex falls back to uniform weights if its weights nearly cancel.
    Cotangent,
};

struct SmoothOptions {
    SmoothMethod method = SmoothMethod::Taubin;
    LaplacianWeights weights = LaplacianWeights::Uniform;
    unsigned iterations = 10; ///< Taubin: one iteration = one lambda + one mu step
    double lambda = 0.5;
    double mu = -0.53;
    bool fix_boundary = true; ///< keep boundary vertices of open meshes in place
};

/// Smooths vertex positions in place. Connectivity is unchanged.
void smooth(Mesh& mesh, const SmoothOptions& options = {});

/// Roughness metric used to evaluate smoothing: mean length of the uniform
/// Laplacian vector (p_i minus the average of its neighbours) over interior
/// vertices, divided by the mean edge length so it is scale-invariant.
double laplacian_roughness(const Mesh& mesh);

} // namespace meshkit
