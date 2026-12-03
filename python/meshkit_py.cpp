// pybind11 bindings: meshes cross the boundary as NumPy arrays
// V (float64, n x 3) and F (uint32, m x 3).

#include "meshkit/meshkit.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <optional>
#include <string>

namespace py = pybind11;
using namespace meshkit;

namespace {

using VertexArray = py::array_t<double, py::array::c_style | py::array::forcecast>;
using FaceArray = py::array_t<std::uint32_t, py::array::c_style | py::array::forcecast>;

Mesh to_mesh(const VertexArray& V, const FaceArray& F) {
    if (V.ndim() != 2 || V.shape(1) != 3) {
        throw py::value_error("V must have shape (n, 3)");
    }
    if (F.ndim() != 2 || F.shape(1) != 3) {
        throw py::value_error("F must have shape (m, 3)");
    }
    Mesh m;
    m.reserve(static_cast<std::size_t>(V.shape(0)), static_cast<std::size_t>(F.shape(0)));
    auto v = V.unchecked<2>();
    for (py::ssize_t i = 0; i < v.shape(0); ++i) {
        m.add_vertex({v(i, 0), v(i, 1), v(i, 2)});
    }
    auto f = F.unchecked<2>();
    for (py::ssize_t i = 0; i < f.shape(0); ++i) {
        m.add_face(f(i, 0), f(i, 1), f(i, 2));
    }
    m.validate();
    return m;
}

py::tuple from_mesh(const Mesh& m) {
    VertexArray V({static_cast<py::ssize_t>(m.num_vertices()), py::ssize_t{3}});
    FaceArray F({static_cast<py::ssize_t>(m.num_faces()), py::ssize_t{3}});
    auto v = V.mutable_unchecked<2>();
    for (py::ssize_t i = 0; i < v.shape(0); ++i) {
        const Vec3& p = m.vertices()[static_cast<std::size_t>(i)];
        v(i, 0) = p.x;
        v(i, 1) = p.y;
        v(i, 2) = p.z;
    }
    auto f = F.mutable_unchecked<2>();
    for (py::ssize_t i = 0; i < f.shape(0); ++i) {
        const Triangle& t = m.faces()[static_cast<std::size_t>(i)];
        f(i, 0) = t[0];
        f(i, 1) = t[1];
        f(i, 2) = t[2];
    }
    return py::make_tuple(V, F);
}

py::dict info(const VertexArray& V, const FaceArray& F) {
    const Mesh m = to_mesh(V, F);
    const TopologyReport r = analyze_topology(m);
    const AABB box = bounding_box(m);
    py::dict d;
    d["vertices"] = m.num_vertices();
    d["faces"] = m.num_faces();
    d["edges"] = r.edges;
    d["area"] = surface_area(m);
    d["volume"] = r.closed() ? py::cast(signed_volume(m)) : py::none();
    d["aabb_min"] = py::make_tuple(box.min.x, box.min.y, box.min.z);
    d["aabb_max"] = py::make_tuple(box.max.x, box.max.y, box.max.z);
    d["manifold"] = r.manifold();
    d["oriented"] = r.oriented();
    d["watertight"] = r.watertight();
    d["boundary_loops"] = r.boundary_loops;
    d["components"] = r.components;
    d["euler_characteristic"] = r.euler_characteristic;
    const auto g = r.genus();
    d["genus"] = g ? py::cast(*g) : py::none();
    return d;
}

py::tuple simplify_py(const VertexArray& V, const FaceArray& F, std::optional<double> ratio,
                      std::optional<std::size_t> faces) {
    if (ratio.has_value() == faces.has_value()) {
        throw py::value_error("pass exactly one of ratio= or faces=");
    }
    Mesh m = to_mesh(V, F);
    SimplifyOptions opt;
    if (ratio) {
        opt.target_ratio = *ratio;
    } else {
        opt.target_faces = *faces;
    }
    {
        py::gil_scoped_release release;
        simplify(m, opt);
    }
    return from_mesh(m);
}

py::tuple smooth_py(const VertexArray& V, const FaceArray& F, const std::string& method,
                    const std::string& weights, unsigned iterations, double lam, double mu) {
    Mesh m = to_mesh(V, F);
    SmoothOptions opt;
    if (method == "taubin") {
        opt.method = SmoothMethod::Taubin;
    } else if (method == "laplacian") {
        opt.method = SmoothMethod::Laplacian;
    } else {
        throw py::value_error("method must be 'taubin' or 'laplacian'");
    }
    if (weights == "uniform") {
        opt.weights = LaplacianWeights::Uniform;
    } else if (weights == "cotan") {
        opt.weights = LaplacianWeights::Cotangent;
    } else {
        throw py::value_error("weights must be 'uniform' or 'cotan'");
    }
    opt.iterations = iterations;
    opt.lambda = lam;
    opt.mu = mu;
    {
        py::gil_scoped_release release;
        smooth(m, opt);
    }
    return from_mesh(m);
}

} // namespace

PYBIND11_MODULE(meshkit, mod) {
    mod.doc() = "Triangle mesh processing (meshkit C++17 library)";
    mod.attr("__version__") = kVersion;

    py::register_exception<MeshError>(mod, "MeshError", PyExc_ValueError);

    mod.def(
        "load", [](const std::string& path) { return from_mesh(load_mesh(path)); }, py::arg("path"),
        "Load an .obj or .stl file. Returns (V, F).");
    mod.def(
        "save",
        [](const std::string& path, const VertexArray& V, const FaceArray& F, bool ascii) {
            save_mesh(path, to_mesh(V, F), ascii ? StlFormat::Ascii : StlFormat::Binary);
        },
        py::arg("path"), py::arg("V"), py::arg("F"), py::arg("ascii") = false,
        "Save to .obj or .stl (binary unless ascii=True).");
    mod.def("info", &info, py::arg("V"), py::arg("F"), "Geometry and topology summary as a dict.");
    mod.def("simplify", &simplify_py, py::arg("V"), py::arg("F"), py::kw_only(),
            py::arg("ratio") = py::none(), py::arg("faces") = py::none(),
            "QEM simplification to a face ratio or count. Returns (V, F).");
    mod.def("smooth", &smooth_py, py::arg("V"), py::arg("F"), py::kw_only(),
            py::arg("method") = "taubin", py::arg("weights") = "uniform",
            py::arg("iterations") = 10, py::arg("lam") = 0.5, py::arg("mu") = -0.53,
            "Laplacian or Taubin smoothing. Returns (V, F).");
    mod.def(
        "icosphere",
        [](unsigned level, double radius) { return from_mesh(make_icosphere(radius, level)); },
        py::arg("level") = 3, py::arg("radius") = 1.0);
    mod.def("cube", [](double size) { return from_mesh(make_cube(size)); }, py::arg("size") = 1.0);
    mod.def(
        "torus", [](double major, double minor) { return from_mesh(make_torus(major, minor)); },
        py::arg("major_radius") = 1.0, py::arg("minor_radius") = 0.3);
}
