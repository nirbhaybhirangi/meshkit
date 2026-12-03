// meshkit command-line tool: inspect, convert, generate, weld, smooth and
// simplify triangle meshes.

#include "meshkit/meshkit.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace meshkit;

namespace {

const char* const kUsage = R"(meshkit - triangle mesh processing

usage:
  meshkit info <mesh>
  meshkit convert <in> <out> [--ascii]
  meshkit generate <cube|uvsphere|icosphere|torus|grid> <out>
                   [--level N] [--radius R] [--size S] [--slices N] [--stacks N]
                   [--major R] [--minor r] [--segments N]
  meshkit weld <in> <out> [--eps 1e-6]
  meshkit noise <in> <out> [--sigma 0.01] [--seed 1]
  meshkit smooth <in> <out> [--method taubin|laplacian] [--weights uniform|cotan]
                 [--iters 10] [--lambda 0.5] [--mu -0.53] [--free-boundary]
  meshkit simplify <in> <out> (--ratio R | --faces N) [--max-error E]

Formats are chosen by extension: .obj, .stl (binary unless --ascii).
)";

/// Thrown for bad command-line usage (exit code 2).
struct UsageError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

/// Positional arguments plus --name value options and --flag switches.
class Args {
public:
    Args(int argc, char** argv, const std::set<std::string>& flags) {
        for (int i = 2; i < argc; ++i) {
            const std::string a = argv[i];
            if (a.size() > 2 && a.compare(0, 2, "--") == 0) {
                const std::string name = a.substr(2);
                if (flags.count(name) != 0) {
                    flags_.insert(name);
                } else if (i + 1 < argc) {
                    options_[name] = argv[++i];
                } else {
                    throw UsageError("option --" + name + " needs a value");
                }
            } else {
                positional_.push_back(a);
            }
        }
    }

    const std::string& pos(std::size_t i, const char* what) const {
        if (i >= positional_.size()) {
            throw UsageError(std::string("missing argument: ") + what);
        }
        return positional_[i];
    }
    bool flag(const std::string& name) const { return flags_.count(name) != 0; }
    bool has(const std::string& name) const { return options_.count(name) != 0; }
    std::string str(const std::string& name, const std::string& fallback) const {
        auto it = options_.find(name);
        return it == options_.end() ? fallback : it->second;
    }
    double num(const std::string& name, double fallback) const {
        auto it = options_.find(name);
        if (it == options_.end()) {
            return fallback;
        }
        try {
            std::size_t used = 0;
            const double v = std::stod(it->second, &used);
            if (used != it->second.size()) {
                throw std::invalid_argument("trailing characters");
            }
            return v;
        } catch (const std::exception&) {
            throw UsageError("--" + name + " expects a number, got '" + it->second + "'");
        }
    }
    unsigned uint(const std::string& name, unsigned fallback) const {
        const double v = num(name, fallback);
        if (v < 0 || v != static_cast<double>(static_cast<unsigned>(v))) {
            throw UsageError("--" + name + " expects a non-negative integer");
        }
        return static_cast<unsigned>(v);
    }
    void check_known(const std::set<std::string>& known) const {
        for (const auto& kv : options_) {
            if (known.count(kv.first) == 0) {
                throw UsageError("unknown option --" + kv.first);
            }
        }
    }

private:
    std::vector<std::string> positional_;
    std::map<std::string, std::string> options_;
    std::set<std::string> flags_;
};

class Timer {
public:
    double ms() const {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start_)
            .count();
    }

private:
    std::chrono::steady_clock::time_point start_ = std::chrono::steady_clock::now();
};

std::string fmt(const Vec3& v) {
    char buf[96];
    std::snprintf(buf, sizeof(buf), "(%.6g, %.6g, %.6g)", v.x, v.y, v.z);
    return buf;
}

const char* yes_no(bool b) {
    return b ? "yes" : "no";
}

void save(const std::string& path, const Mesh& m, bool ascii) {
    save_mesh(path, m, ascii ? StlFormat::Ascii : StlFormat::Binary);
}

int cmd_info(const Args& args) {
    const std::string path = args.pos(0, "mesh");
    Timer t;
    const Mesh m = load_mesh(path);
    const double load_ms = t.ms();
    const TopologyReport r = analyze_topology(m);
    const AABB box = bounding_box(m);
    const BoundingSphere bs = bounding_sphere(m);
    const auto genus = r.genus();

    std::printf("file              %s\n", path.c_str());
    std::printf("vertices          %zu (%zu isolated)\n", m.num_vertices(), r.isolated_vertices);
    std::printf("faces             %zu\n", m.num_faces());
    std::printf("edges             %zu (%zu boundary, %zu non-manifold)\n", r.edges,
                r.boundary_edges, r.non_manifold_edges);
    std::printf("surface area      %.6g\n", surface_area(m));
    if (r.closed()) {
        std::printf("volume            %.6g\n", signed_volume(m));
    } else {
        std::printf("volume            n/a (mesh is open)\n");
    }
    std::printf("centroid          %s\n", fmt(surface_centroid(m)).c_str());
    std::printf("aabb min          %s\n", fmt(box.min).c_str());
    std::printf("aabb max          %s\n", fmt(box.max).c_str());
    std::printf("bounding sphere   center %s radius %.6g\n", fmt(bs.center).c_str(), bs.radius);
    std::printf("edge manifold     %s\n", yes_no(r.edge_manifold()));
    std::printf("vertex manifold   %s (%zu non-manifold vertices)\n", yes_no(r.vertex_manifold()),
                r.non_manifold_vertices);
    std::printf("oriented          %s\n", yes_no(r.oriented()));
    std::printf("watertight        %s\n", yes_no(r.watertight()));
    std::printf("boundary loops    %zu\n", r.boundary_loops);
    std::printf("components        %zu\n", r.components);
    std::printf("euler char        %ld\n", r.euler_characteristic);
    if (genus) {
        std::printf("genus             %ld\n", *genus);
    } else {
        std::printf("genus             n/a (needs an oriented manifold)\n");
    }
    std::printf("load time         %.1f ms\n", load_ms);
    return 0;
}

int cmd_convert(const Args& args) {
    const Mesh m = load_mesh(args.pos(0, "input"));
    save(args.pos(1, "output"), m, args.flag("ascii"));
    std::printf("wrote %s (%zu vertices, %zu faces)\n", args.pos(1, "output").c_str(),
                m.num_vertices(), m.num_faces());
    return 0;
}

int cmd_generate(const Args& args) {
    args.check_known({"level", "radius", "size", "slices", "stacks", "major", "minor", "segments"});
    const std::string shape = args.pos(0, "shape");
    const std::string out = args.pos(1, "output");
    Mesh m;
    if (shape == "cube") {
        m = make_cube(args.num("size", 1.0));
    } else if (shape == "icosphere") {
        m = make_icosphere(args.num("radius", 1.0), args.uint("level", 3));
    } else if (shape == "uvsphere") {
        m = make_uv_sphere(args.num("radius", 1.0), args.uint("slices", 32),
                           args.uint("stacks", 16));
    } else if (shape == "torus") {
        const unsigned seg = args.uint("segments", 48);
        m = make_torus(args.num("major", 1.0), args.num("minor", 0.3), seg, seg / 2);
    } else if (shape == "grid") {
        m = make_grid(args.uint("segments", 10), args.num("size", 1.0));
    } else {
        throw UsageError("unknown shape '" + shape + "'");
    }
    save(out, m, args.flag("ascii"));
    std::printf("generated %s: %zu vertices, %zu faces -> %s\n", shape.c_str(), m.num_vertices(),
                m.num_faces(), out.c_str());
    return 0;
}

int cmd_weld(const Args& args) {
    args.check_known({"eps"});
    Mesh m = load_mesh(args.pos(0, "input"));
    const std::size_t before = m.num_vertices();
    const WeldResult r = weld_vertices(m, args.num("eps", 1e-6));
    save(args.pos(1, "output"), m, args.flag("ascii"));
    std::printf("welded %zu -> %zu vertices (%zu merged, %zu degenerate faces removed)\n", before,
                m.num_vertices(), r.merged_vertices, r.removed_faces);
    return 0;
}

int cmd_noise(const Args& args) {
    args.check_known({"sigma", "seed"});
    Mesh m = load_mesh(args.pos(0, "input"));
    perturb_vertices(m, args.num("sigma", 0.01), args.uint("seed", 1));
    save(args.pos(1, "output"), m, args.flag("ascii"));
    std::printf("added Gaussian noise (sigma %g) to %zu vertices\n", args.num("sigma", 0.01),
                m.num_vertices());
    return 0;
}

int cmd_smooth(const Args& args) {
    args.check_known({"method", "weights", "iters", "lambda", "mu"});
    Mesh m = load_mesh(args.pos(0, "input"));
    SmoothOptions opt;
    const std::string method = args.str("method", "taubin");
    if (method == "taubin") {
        opt.method = SmoothMethod::Taubin;
    } else if (method == "laplacian") {
        opt.method = SmoothMethod::Laplacian;
    } else {
        throw UsageError("--method must be taubin or laplacian");
    }
    const std::string weights = args.str("weights", "uniform");
    if (weights == "uniform") {
        opt.weights = LaplacianWeights::Uniform;
    } else if (weights == "cotan") {
        opt.weights = LaplacianWeights::Cotangent;
    } else {
        throw UsageError("--weights must be uniform or cotan");
    }
    opt.iterations = args.uint("iters", 10);
    opt.lambda = args.num("lambda", 0.5);
    opt.mu = args.num("mu", -0.53);
    opt.fix_boundary = !args.flag("free-boundary");

    const double rough_before = laplacian_roughness(m);
    const double vol_before = signed_volume(m);
    Timer t;
    smooth(m, opt);
    const double ms = t.ms();
    save(args.pos(1, "output"), m, args.flag("ascii"));
    std::printf("%s smoothing (%s weights), %u iterations in %.1f ms\n", method.c_str(),
                weights.c_str(), opt.iterations, ms);
    std::printf("roughness %.4f -> %.4f, signed volume %.6g -> %.6g\n", rough_before,
                laplacian_roughness(m), vol_before, signed_volume(m));
    return 0;
}

int cmd_simplify(const Args& args) {
    args.check_known({"ratio", "faces", "max-error"});
    if (args.has("ratio") == args.has("faces")) {
        throw UsageError("give exactly one of --ratio or --faces");
    }
    Mesh m = load_mesh(args.pos(0, "input"));
    SimplifyOptions opt;
    opt.target_ratio = args.num("ratio", 0.5);
    opt.target_faces = args.uint("faces", 0);
    opt.max_error = args.num("max-error", opt.max_error);
    Timer t;
    const SimplifyResult r = simplify(m, opt);
    const double ms = t.ms();
    save(args.pos(1, "output"), m, args.flag("ascii"));
    std::printf("simplified %zu -> %zu faces (%zu -> %zu vertices) in %.1f ms\n", r.faces_before,
                r.faces_after, r.vertices_before, r.vertices_after, ms);
    std::printf("%zu collapses, %zu rejected by manifold/flip checks, max quadric error %.3g\n",
                r.collapses, r.rejected, r.max_cost);
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fputs(kUsage, stderr);
        return 2;
    }
    const std::string cmd = argv[1];
    if (cmd == "-h" || cmd == "--help" || cmd == "help") {
        std::fputs(kUsage, stdout);
        return 0;
    }
    if (cmd == "--version" || cmd == "version") {
        std::printf("meshkit %s\n", kVersion);
        return 0;
    }
    try {
        const Args args(argc, argv, {"ascii", "free-boundary"});
        if (cmd == "info") {
            return cmd_info(args);
        }
        if (cmd == "convert") {
            return cmd_convert(args);
        }
        if (cmd == "generate") {
            return cmd_generate(args);
        }
        if (cmd == "weld") {
            return cmd_weld(args);
        }
        if (cmd == "noise") {
            return cmd_noise(args);
        }
        if (cmd == "smooth") {
            return cmd_smooth(args);
        }
        if (cmd == "simplify") {
            return cmd_simplify(args);
        }
        throw UsageError("unknown command '" + cmd + "'");
    } catch (const UsageError& e) {
        std::fprintf(stderr, "meshkit: %s\n\n%s", e.what(), kUsage);
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "meshkit: error: %s\n", e.what());
        return 1;
    }
}
