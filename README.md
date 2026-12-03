# meshkit

A small C++17 library and command-line tool for triangle-mesh processing: half-edge topology, geometry queries, Laplacian/Taubin smoothing and quadric-error-metric simplification.

![CI](https://github.com/nirbhaybhirangi/meshkit/actions/workflows/ci.yml/badge.svg)
![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)
![C++17](https://img.shields.io/badge/C%2B%2B-17-blue.svg)

## Overview

meshkit reads OBJ and STL files into an indexed face set, builds a half-edge structure for adjacency queries, checks topology (manifoldness, watertightness, genus, components) and runs two classic geometry-processing algorithms: Laplacian/Taubin smoothing and Garland–Heckbert QEM simplification. It has no dependencies beyond the C++17 standard library. GoogleTest is fetched for tests and pybind11 is used for the optional Python module.

Procedural generators (cube, UV sphere, icosphere, torus, grid) supply all test fixtures, benchmark inputs and demo meshes, so the repository contains no third-party models.

![QEM simplification of an icosphere](docs/simplify.png)
![Laplacian vs Taubin smoothing](docs/smooth.png)

*Both images were produced by `scripts/render.py`, which runs the `meshkit` CLI and draws the OBJ files it writes. The volume labels show Laplacian shrinkage and Taubin's preservation of the enclosed volume (the clean sphere has volume 4.187).*

## Features

- **I/O**
  - OBJ: reads `v`/`f`, skips `vt`/`vn`/groups/materials, fan-triangulates polygons and supports negative indices.
  - STL: ASCII and binary, read and write. Binary files are detected by size and use explicit little-endian encoding.
  - Errors are typed (`IoError`, `ParseError` with a line number, `TopologyError`).
- **Data structures**
  - `Mesh`: an indexed face set.
  - `HalfEdgeMesh`: twin/next/prev/origin/face links, plus boundary half-edges joined into loops.
  - Queries: one-ring, valence, incident faces, boundary loops and bow-tie vertex detection.
  - `UnionFind` (path compression and union by rank) and `SpatialHashGrid`.
- **Geometry**
  - Face normals and area-weighted vertex normals.
  - Surface area.
  - Signed volume via the divergence theorem.
  - Surface and solid centroids.
  - AABB and Ritter bounding sphere.
  - Point–triangle distance and vertex-sampled Hausdorff distance.
- **Topology**
  - Edge and vertex manifoldness, boundary edges and loops, orientation consistency and watertightness.
  - Euler characteristic and genus.
  - Connected components via union-find.
  - Epsilon vertex welding with a spatial hash grid.
- **Smoothing**
  - Explicit Laplacian with uniform or cotangent weights.
  - Taubin λ|μ smoothing.
  - Optional pinned boundary.
- **Simplification**
  - QEM edge collapse (Garland & Heckbert 1997) with a min-heap and lazy deletion through per-vertex versions.
  - Optimal placement, falling back to the endpoints or the midpoint.
  - Link-condition and duplicate-face checks that keep the mesh manifold.
  - Face-flip check and boundary penalty planes.
  - Stops at a target face count, ratio or error bound.
- **CLI** with `info`, `convert`, `generate`, `weld`, `noise`, `smooth` and `simplify`.
- **Python bindings** (optional): NumPy arrays in and out for `load`, `save`, `info`, `simplify` and `smooth`.

## Architecture

```mermaid
flowchart LR
    IO["io<br/>OBJ / STL readers and writers"] --> M["Mesh<br/>indexed face set"]
    GEN["generators<br/>cube, spheres, torus, grid"] --> M
    M --> HE["HalfEdgeMesh<br/>twin / next / prev"]
    M --> GEO["geometry<br/>normals, area, volume, bounds"]
    M --> TOP["topology<br/>manifold, genus, components, weld"]
    M --> ALG["algorithms<br/>smoothing, QEM simplify"]
    UF["UnionFind"] --> TOP
    SH["SpatialHashGrid"] --> TOP
    TOP --> ALG
    HE --> TESTS["tests / validation"]
    GEO --> CLI["meshkit CLI"]
    TOP --> CLI
    ALG --> CLI
    ALG --> PY["Python bindings"]
    IO --> CLI
```

- `Mesh` is the exchange type. It is a plain vertex array plus a triangle array, so every module can accept any triangle soup, including broken input.
- `HalfEdgeMesh` is built from a `Mesh` when constant-time adjacency is needed. It rejects non-manifold edges, so the topology checks work directly on the indexed mesh instead.
- The algorithms keep their own compact adjacency (a CSR neighbour list for smoothing, vertex-to-face lists for QEM), because they need to mutate the mesh.
- The CLI and the Python module are thin layers over the library.

### Half-edge structure in short

Every undirected edge is stored as two opposite **half-edges**. Each half-edge records its `origin` vertex, its `twin` (the opposite half-edge), the `next` and `prev` half-edges around its face, and the `face` on its left. For triangles, `next(next(next(h))) == h` and always `twin(twin(h)) == h`.

On an open mesh, a border edge has only one face, so meshkit adds a **boundary half-edge** with no face as its twin and links these into closed boundary loops. As a result, every half-edge has a valid twin, and the one-ring of a vertex is a single loop: starting from an outgoing half-edge `h`, `next(twin(h))` is the next outgoing half-edge around the same vertex. Valence, neighbours, incident faces and boundary detection all use this one rule. A vertex where two fans of triangles touch (a "bow tie") is detected because rotation does not reach all of its outgoing half-edges.

### QEM in short

Each face plane is `n·x + d = 0` with `|n| = 1`. Its fundamental quadric is

```
K_p = p pᵀ,   p = (a, b, c, d)ᵀ,   error(v) = vᵀ K_p v = (n·v + d)²   with v = (x, y, z, 1)
```

Each vertex carries `Q_i = Σ area_f · K_f` over its incident faces. This sums squared distances to the original planes, weighted by face area. Collapsing edge `(v1, v2)` uses `Q = Q1 + Q2`, and the new position minimises `vᵀ Q v`. Setting the gradient to zero gives the 3×3 system

```
| q11 q12 q13 |       | q14 |
| q12 q22 q23 | v = - | q24 |
| q13 q23 q33 |       | q34 |
```

When that matrix is near-singular (for example, a flat region where all planes coincide), meshkit falls back to the endpoints or the midpoint. Every edge goes into a min-heap keyed by its cost. Popped entries are discarded if either endpoint's version counter changed since the entry was pushed (lazy deletion). A collapse is accepted only if all of these hold:

- the endpoints' common neighbours are exactly the vertices opposite the edge (link condition, which keeps the mesh manifold);
- it creates no duplicate face;
- no surrounding face flips or becomes degenerate.

## Build

Requirements: CMake 3.20+ and a C++17 compiler. It is built and tested locally with MinGW-w64 GCC 8.1; CI builds it with GCC on Ubuntu and MSVC on Windows. GoogleTest v1.14.0 is downloaded by CMake `FetchContent` when tests are enabled.

**Linux / macOS**

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

**Windows (MSVC)**: run this from a Developer PowerShell:

```powershell
cmake -S . -B build
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

**Windows (MinGW-w64)**: with `g++` and Ninja on `PATH` (for example, `pip install cmake ninja`):

```bash
cmake --preset release      # Ninja, Release, -O2, warnings as errors
cmake --build --preset release
ctest --preset release
```

The `dev` preset is a Debug build with warnings as errors. CMake options:

| Option | Default | Effect |
|---|---|---|
| `MESHKIT_BUILD_TESTS` | ON at top level | GoogleTest suite and CLI smoke tests |
| `MESHKIT_BUILD_CLI` | ON | `meshkit` executable |
| `MESHKIT_BUILD_BENCH` | ON at top level | `meshkit_bench` |
| `MESHKIT_BUILD_PYTHON` | OFF | pybind11 module (see below) |
| `MESHKIT_WARNINGS_AS_ERRORS` | OFF | `-Werror` / `/WX` |

Targets: `meshkit` (static library), `meshkit_cli` (executable named `meshkit`), `meshkit_tests` and `meshkit_bench`.

## Usage

### CLI

```bash
meshkit generate icosphere --level 5 sphere.obj
meshkit info sphere.obj
```

Output on this machine:

```
file              sphere.obj
vertices          10242 (0 isolated)
faces             20480
edges             30720 (0 boundary, 0 non-manifold)
surface area      12.5626
volume            4.18652
centroid          (4.7027e-16, -1.59615e-16, 1.11659e-16)
aabb min          (-1, -1, -1)
aabb max          (1, 1, 1)
bounding sphere   center (-4.04934e-11, 1.28297e-10, 5.76444e-11) radius 1
edge manifold     yes
vertex manifold   yes (0 non-manifold vertices)
oriented          yes
watertight        yes
boundary loops    0
components        1
euler char        2
genus             0
load time         112.8 ms
```

More commands (the output lines were printed by these runs; the `weld` line is a usage example):

```bash
$ meshkit simplify sphere.obj sphere_10.obj --ratio 0.1      # or --faces 2048
simplified 20480 -> 2048 faces (10242 -> 1026 vertices) in 260.3 ms
9216 collapses, 0 rejected by manifold/flip checks, max quadric error 1.13e-07

$ meshkit noise sphere.obj noisy.obj --sigma 0.01
added Gaussian noise (sigma 0.01) to 10242 vertices
$ meshkit smooth noisy.obj smooth.obj --method taubin --iters 10
taubin smoothing (uniform weights), 10 iterations in 37.7 ms
roughness 0.4033 -> 0.0605, signed volume 4.18744 -> 4.18988

$ meshkit generate torus torus.stl            # binary STL
generated torus: 1152 vertices, 2304 faces -> torus.stl
$ meshkit convert torus.stl torus.obj         # add --ascii for ASCII STL output
wrote torus.obj (1152 vertices, 2304 faces)
$ meshkit info torus.obj | grep genus
genus             1

$ meshkit weld soup.stl welded.obj --eps 1e-6  # merge near-duplicate vertices
```

`smooth` also accepts `--method laplacian`, `--weights cotan`, `--lambda`, `--mu` and `--free-boundary`. `simplify` accepts `--max-error`. Usage errors exit with code 2, and mesh or file errors exit with code 1.

### C++ API

```cpp
#include "meshkit/meshkit.hpp"

meshkit::Mesh m = meshkit::load_mesh("part.stl");
meshkit::weld_vertices(m, 1e-6);
auto report = meshkit::analyze_topology(m);
if (report.watertight()) {
    double volume = meshkit::signed_volume(m);
}
meshkit::SimplifyOptions opt;
opt.target_ratio = 0.1;
meshkit::simplify(m, opt);
meshkit::save_mesh("part_small.obj", m);
```

Link against the `meshkit::meshkit` target (`add_subdirectory(meshkit)`, then `target_link_libraries(app PRIVATE meshkit::meshkit)`).

### Python

```bash
pip install ./python          # builds the extension with scikit-build-core + pybind11
```

```python
import meshkit
V, F = meshkit.icosphere(level=4)              # V: float64 (n, 3), F: uint32 (m, 3)
V2, F2 = meshkit.simplify(V, F, ratio=0.1)
V3, F3 = meshkit.smooth(V2, F2, method="taubin", iterations=10)
print(meshkit.info(V3, F3)["watertight"])
```

The module was built and its tests passed locally with MinGW-w64 GCC 8.1 and CPython 3.13 on Windows. On MinGW, the module links the GCC runtime statically, because Python does not search `PATH` for DLLs. CI builds and tests it on Ubuntu with CPython 3.12.

## Results

All numbers below were measured on one laptop: Intel Core i7-1355U, Windows 11, MinGW-w64 GCC 8.1, Release build with `-O2` (the `release` preset), single-threaded. The inputs are synthetic icospheres from the built-in generator.

### Benchmark

```bash
cmake --preset release && cmake --build --preset release
cd build/release && ./meshkit_bench --repeats 5 --max-level 7
```

Median of 5 runs, in milliseconds:

| Faces | Vertices | Load OBJ | Load binary STL | Half-edge build | Topology report | Taubin smooth (10 it) | QEM to 10% |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20,480 | 10,242 | 87.2 | 31.0 | 31.0 | 17.0 | 28.3 | 221.4 |
| 81,920 | 40,962 | 393.9 | 141.1 | 177.9 | 68.6 | 125.1 | 978.1 |
| 327,680 | 163,842 | 1732.4 | 660.8 | 1120.4 | 434.3 | 647.9 | 4988.8 |

Timings on a laptop CPU vary by roughly ±20% between runs. OBJ parsing is dominated by `strtod`. Binary STL load includes merging identical corners through a hash map.

### Quality checks (from the test suite)

Run `./build/release/tests/meshkit_tests`. Tests that measure something print a `[ measured ]` line:

| Check | Result |
|---|---|
| QEM, icosphere level 4 (5,120 faces) → 10% | 512 faces, Hausdorff distance to the input 0.0109, max radial error 0.0073 (radius 1) |
| QEM, same input → 2% | 102 faces, Hausdorff distance 0.0551, max radial error 0.0362 |
| QEM on a closed icosphere (10% and 2%) and on a torus (20%) | stays watertight, oriented and manifold with unchanged genus; on the sphere no face normal points inward |
| Volume change vs the clean sphere after 20 iterations on a noisy icosphere (σ = 0.01, λ = 0.5, μ = −0.53) | uniform Laplacian 8.18% loss, Taubin 0.53% |
| Cotangent vs uniform weights on a flat grid with in-plane jitter (3 iterations) | max drift 1.8e-16 vs 1.07e-2: cotangent weights reproduce linear functions exactly |
| Cotangent-weighted Taubin, 10 iterations, noisy sphere | RMS radial error 0.0100 → 0.0041 |
| Icosphere area and volume vs 4πr² and 4/3πr³ | error decreases with every level, below 0.2% at level 5 |

## Testing

```bash
ctest --test-dir build --output-on-failure     # 67 GoogleTest cases + 7 CLI smoke tests
pip install ./python pytest && pytest -q python/tests
```

The tests cover:

- **I/O:** OBJ and STL round trips (ASCII and binary), byte layout checks, and malformed input with the expected error line.
- **Half-edge invariants:** `twin(twin(h)) == h`, `next³(h) == h`, boundary loops on open meshes, and rejection of non-manifold edges.
- **Geometry and topology:**
  - a unit cube has area 6 and volume 1;
  - icosphere area and volume converge to the sphere's values;
  - genus is 0 for a sphere and 1 for a torus;
  - union-find finds 2 components in two disjoint cubes;
  - welding turns a triangle soup back into a closed cube.
- **Smoothing:** noise reduction, Taubin vs Laplacian volume preservation, and fixed boundaries.
- **QEM:** target face counts, manifold and watertight output, bounded Hausdorff error, no flipped faces, preserved genus and preserved open boundaries.

## Project structure

```
include/meshkit/   public headers (mesh, io, half_edge, geometry, topology, smoothing, simplify, ...)
src/               library implementation
cli/main.cpp       meshkit command-line tool
bench/bench.cpp    meshkit_bench
tests/             GoogleTest suites + CLI smoke tests (CMake)
python/            pybind11 module, pyproject.toml (scikit-build-core), pytest
scripts/render.py  renders docs/*.png by running the CLI
docs/              images used in this README
```

## Roadmap

These are not implemented yet:

- PLY reader/writer, and OBJ normals/UVs carried through processing.
- BVH for fast ray casting and closest-point queries. The Hausdorff distance here is a brute-force O(V·F) evaluation tool.
- Mesh booleans (union, difference, intersection).
- Hole filling, and isotropic remeshing with edge split, flip and collapse on the half-edge structure.
- An implicit (sparse linear solve) Laplacian for large time steps.
- Parallel smoothing and parallel quadric initialisation.

## License

MIT, see [LICENSE](LICENSE).
