# meshkit Python bindings

pybind11 bindings for the meshkit C++17 library. Meshes are exchanged as NumPy
arrays: `V` is `float64` with shape `(n, 3)` and `F` is `uint32` with shape `(m, 3)`.

```bash
pip install ./python        # from the repository root; needs a C++17 compiler and CMake
```

```python
import meshkit

V, F = meshkit.icosphere(level=4)
print(meshkit.info(V, F)["watertight"])  # True
V2, F2 = meshkit.simplify(V, F, ratio=0.1)
V3, F3 = meshkit.smooth(V2, F2, method="taubin", iterations=10)
meshkit.save("out.obj", V3, F3)
```

See the main README for details.
