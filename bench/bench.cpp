// Micro-benchmarks for meshkit on generated icospheres.
//
// usage: meshkit_bench [--repeats N] [--max-level L]
// Prints a Markdown table of median wall-clock times in milliseconds.

#include "meshkit/meshkit.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

using namespace meshkit;

namespace {

/// Runs `fn` `repeats` times and returns the median duration in ms.
/// `setup` runs before each repetition and is not timed.
double median_ms(int repeats, const std::function<void()>& setup, const std::function<void()>& fn) {
    std::vector<double> times;
    for (int i = 0; i < repeats; ++i) {
        setup();
        const auto start = std::chrono::steady_clock::now();
        fn();
        const auto stop = std::chrono::steady_clock::now();
        times.push_back(std::chrono::duration<double, std::milli>(stop - start).count());
    }
    std::sort(times.begin(), times.end());
    return times[times.size() / 2];
}

} // namespace

int main(int argc, char** argv) {
    int repeats = 3;
    unsigned max_level = 7;
    for (int i = 1; i + 1 < argc; i += 2) {
        const std::string a = argv[i];
        if (a == "--repeats") {
            repeats = std::max(1, std::atoi(argv[i + 1]));
        } else if (a == "--max-level") {
            max_level = static_cast<unsigned>(std::atoi(argv[i + 1]));
        }
    }

    std::printf("| Faces | Vertices | Load OBJ | Load binary STL | Half-edge build | Topology "
                "report | Taubin smooth (10 it) | QEM to 10%% |\n");
    std::printf("|---:|---:|---:|---:|---:|---:|---:|---:|\n");

    for (unsigned level = 5; level <= max_level; ++level) {
        const Mesh sphere = make_icosphere(1.0, level);
        const std::string obj = "bench_tmp_L" + std::to_string(level) + ".obj";
        const std::string stl = "bench_tmp_L" + std::to_string(level) + ".stl";
        save_obj(obj, sphere);
        save_stl(stl, sphere, StlFormat::Binary);

        const auto none = [] {};
        Mesh work;
        std::size_t sink = 0; // keeps results observable so nothing is optimised away

        const double t_obj = median_ms(repeats, none, [&] { sink += load_obj(obj).num_faces(); });
        const double t_stl = median_ms(repeats, none, [&] { sink += load_stl(stl).num_faces(); });
        const double t_he =
            median_ms(repeats, none, [&] { sink += HalfEdgeMesh(sphere).num_half_edges(); });
        const double t_topo =
            median_ms(repeats, none, [&] { sink += analyze_topology(sphere).edges; });
        const double t_smooth =
            median_ms(repeats, [&] { work = sphere; }, [&] { smooth(work, SmoothOptions{}); });
        const double t_qem = median_ms(
            repeats, [&] { work = sphere; },
            [&] {
                SimplifyOptions opt;
                opt.target_ratio = 0.1;
                sink += simplify(work, opt).faces_after;
            });

        std::printf("| %zu | %zu | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f |\n", sphere.num_faces(),
                    sphere.num_vertices(), t_obj, t_stl, t_he, t_topo, t_smooth, t_qem);
        std::fflush(stdout);
        std::remove(obj.c_str());
        std::remove(stl.c_str());
        if (sink == 0) {
            std::printf("unexpected empty result\n");
        }
    }
    std::printf("\nmedian of %d runs, times in milliseconds\n", repeats);
    return 0;
}
