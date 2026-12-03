# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [1.0.0] - 2026-12-02

### Added
- `Mesh` indexed face set with validation and clean-up helpers.
- OBJ reader/writer (fan triangulation, negative indices, line-numbered errors).
- ASCII and binary STL reader/writer with explicit little-endian encoding.
- `HalfEdgeMesh` with boundary loops, one-ring, valence and bow-tie detection.
- Geometry: normals, area, divergence-theorem volume, centroids, AABB,
  bounding sphere, point-triangle and Hausdorff distances.
- Topology report: manifoldness, orientation, watertightness, Euler
  characteristic, genus and connected components via union-find.
- Epsilon vertex welding with a spatial hash grid.
- Laplacian (uniform / cotangent) and Taubin smoothing.
- Quadric error metric simplification with link-condition and flip checks.
- Generators: cube, UV sphere, icosphere, torus, grid; seeded vertex noise.
- `meshkit` CLI, `meshkit_bench`, optional pybind11 bindings.
- GoogleTest suite, CLI smoke tests, CI for Ubuntu/GCC and Windows/MSVC.
