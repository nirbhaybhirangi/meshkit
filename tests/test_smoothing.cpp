#include "meshkit/error.hpp"
#include "meshkit/generators.hpp"
#include "meshkit/geometry.hpp"
#include "meshkit/smoothing.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>

using namespace meshkit;

namespace {

Mesh noisy_sphere() {
    Mesh s = make_icosphere(1.0, 4);
    perturb_vertices(s, 0.01, 123);
    return s;
}

double max_displacement(const Mesh& a, const Mesh& b) {
    double worst = 0.0;
    for (std::size_t i = 0; i < a.num_vertices(); ++i) {
        worst = std::max(worst, distance(a.vertices()[i], b.vertices()[i]));
    }
    return worst;
}

} // namespace

TEST(Smoothing, UniformLaplacianReducesRoughness) {
    Mesh m = noisy_sphere();
    const double before = laplacian_roughness(m);
    SmoothOptions opt;
    opt.method = SmoothMethod::Laplacian;
    opt.iterations = 5;
    smooth(m, opt);
    const double after = laplacian_roughness(m);
    EXPECT_LT(after, 0.5 * before) << "before " << before << " after " << after;
}

TEST(Smoothing, CotangentLaplacianRemovesNoise) {
    // Measured as the RMS deviation of vertices from the unit sphere that the
    // noise was added to (a shape-based error, independent of the weights).
    auto radial_rms = [](const Mesh& m) {
        double sum = 0.0;
        for (const Vec3& v : m.vertices()) {
            sum += (norm(v) - 1.0) * (norm(v) - 1.0);
        }
        return std::sqrt(sum / static_cast<double>(m.num_vertices()));
    };
    Mesh m = noisy_sphere();
    const double before = radial_rms(m);
    SmoothOptions opt;
    opt.method = SmoothMethod::Taubin;
    opt.weights = LaplacianWeights::Cotangent;
    opt.iterations = 10;
    smooth(m, opt);
    const double after = radial_rms(m);
    std::printf("[ measured ] cotangent taubin radial RMS %.5f -> %.5f\n", before, after);
    EXPECT_LT(after, 0.6 * before);
}

TEST(Smoothing, TaubinPreservesVolumeBetterThanLaplacian) {
    const Mesh noisy = noisy_sphere();
    const double v0 = signed_volume(make_icosphere(1.0, 4)); // clean reference

    Mesh lap = noisy;
    SmoothOptions lap_opt;
    lap_opt.method = SmoothMethod::Laplacian;
    lap_opt.iterations = 20;
    smooth(lap, lap_opt);

    Mesh taubin = noisy;
    SmoothOptions taubin_opt;
    taubin_opt.method = SmoothMethod::Taubin;
    taubin_opt.iterations = 20;
    smooth(taubin, taubin_opt);

    const double lap_loss = std::abs(signed_volume(lap) - v0) / v0;
    const double taubin_loss = std::abs(signed_volume(taubin) - v0) / v0;
    std::printf("[ measured ] volume change: laplacian %.4f%%, taubin %.4f%%\n", 100 * lap_loss,
                100 * taubin_loss);
    EXPECT_LT(taubin_loss, 0.25 * lap_loss);
    // Both should still remove most of the noise.
    EXPECT_LT(laplacian_roughness(taubin), 0.5 * laplacian_roughness(noisy));
}

TEST(Smoothing, CotangentKeepsPlanarVertexDistribution) {
    // In-plane jitter on a flat grid: the cotangent Laplacian is (nearly) zero
    // for planar meshes, while the uniform one pulls vertices to the
    // neighbour average and visibly moves them.
    Mesh grid = make_grid(16);
    for (std::size_t i = 0; i < grid.num_vertices(); ++i) {
        grid.vertices()[i].x += 0.01 * std::sin(12.9898 * static_cast<double>(i));
        grid.vertices()[i].y += 0.01 * std::cos(78.233 * static_cast<double>(i));
    }
    SmoothOptions opt;
    opt.method = SmoothMethod::Laplacian;
    opt.iterations = 3;

    Mesh uniform = grid;
    smooth(uniform, opt);
    opt.weights = LaplacianWeights::Cotangent;
    Mesh cot = grid;
    smooth(cot, opt);

    const double moved_uniform = max_displacement(grid, uniform);
    const double moved_cot = max_displacement(grid, cot);
    std::printf("[ measured ] in-plane drift: uniform %.2e, cotangent %.2e\n", moved_uniform,
                moved_cot);
    EXPECT_LT(moved_cot, 0.5 * moved_uniform);
    for (const Vec3& v : cot.vertices()) {
        ASSERT_NEAR(v.z, 0.0, 1e-12); // stays planar
    }
}

TEST(Smoothing, BoundaryVerticesStayFixed) {
    Mesh grid = make_grid(8);
    perturb_vertices(grid, 0.01, 5);
    const Mesh before = grid;
    smooth(grid, SmoothOptions{});
    // Vertex 0 is a corner of the grid, vertex 10 is interior (row 1, column 1).
    EXPECT_EQ(grid.vertex(0), before.vertex(0));
    EXPECT_NE(grid.vertex(10), before.vertex(10));
}

TEST(Smoothing, RejectsInvalidParameters) {
    Mesh m = make_cube();
    SmoothOptions bad;
    bad.mu = -0.4; // |mu| must exceed lambda
    EXPECT_THROW(smooth(m, bad), MeshError);
    SmoothOptions zero_iterations;
    zero_iterations.iterations = 0;
    const Mesh before = m;
    smooth(m, zero_iterations);
    EXPECT_EQ(m.vertices(), before.vertices());
}
