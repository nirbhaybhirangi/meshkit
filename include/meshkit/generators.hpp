#pragma once

#include "meshkit/mesh.hpp"

#include <cstdint>

namespace meshkit {

/// Axis-aligned cube centred at the origin with the given edge length
/// (8 vertices, 12 triangles). Area = 6 s^2, volume = s^3.
Mesh make_cube(double size = 1.0);

/// Latitude/longitude sphere with single-vertex poles.
/// `slices` >= 3 segments around the z axis, `stacks` >= 2 bands from pole to pole.
Mesh make_uv_sphere(double radius = 1.0, unsigned slices = 32, unsigned stacks = 16);

/// Sphere made by repeatedly subdividing an icosahedron and projecting the
/// new vertices onto the sphere. Level L has 20 * 4^L faces and
/// 10 * 4^L + 2 vertices; every vertex has valence 5 or 6.
Mesh make_icosphere(double radius = 1.0, unsigned level = 3);

/// Torus around the z axis. Genus 1, so V - E + F = 0.
Mesh make_torus(double major_radius = 1.0, double minor_radius = 0.3, unsigned major_segments = 48,
                unsigned minor_segments = 24);

/// Open, flat square grid in the z = 0 plane with `n` x `n` quads, each split
/// into two triangles. Useful as an open mesh with one boundary loop.
Mesh make_grid(unsigned n = 10, double size = 1.0);

/// Adds isotropic Gaussian noise (standard deviation `sigma`) to every vertex
/// position. Deterministic for a given seed on a given standard library.
void perturb_vertices(Mesh& mesh, double sigma, std::uint32_t seed = 1);

} // namespace meshkit
