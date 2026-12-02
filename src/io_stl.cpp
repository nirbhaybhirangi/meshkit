#include "meshkit/error.hpp"
#include "meshkit/io.hpp"

#include "io_common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <istream>
#include <limits>
#include <ostream>
#include <string>
#include <unordered_map>
#include <utility>

namespace meshkit {
namespace {

static_assert(std::numeric_limits<float>::is_iec559, "binary STL requires IEEE-754 floats");

constexpr std::size_t kHeaderSize = 80;
constexpr std::size_t kTriangleRecordSize = 50; // 12 floats + uint16 attribute

// --- explicit little-endian encoding, independent of host byte order -------

std::uint32_t read_u32_le(const unsigned char* p) {
    return static_cast<std::uint32_t>(p[0]) | (static_cast<std::uint32_t>(p[1]) << 8) |
           (static_cast<std::uint32_t>(p[2]) << 16) | (static_cast<std::uint32_t>(p[3]) << 24);
}

float read_f32_le(const unsigned char* p) {
    const std::uint32_t bits = read_u32_le(p);
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

void write_u32_le(std::ostream& out, std::uint32_t v) {
    const char bytes[4] = {static_cast<char>(v & 0xFFu), static_cast<char>((v >> 8) & 0xFFu),
                           static_cast<char>((v >> 16) & 0xFFu),
                           static_cast<char>((v >> 24) & 0xFFu)};
    out.write(bytes, 4);
}

void write_f32_le(std::ostream& out, double v) {
    const float f = static_cast<float>(v);
    std::uint32_t bits;
    std::memcpy(&bits, &f, sizeof(bits));
    write_u32_le(out, bits);
}

// --- vertex merging ----------------------------------------------------------

/// Builds an indexed mesh from a triangle soup by merging vertices whose
/// coordinates are bit-identical. Fuzzy merging is a separate step (weld).
class SoupBuilder {
public:
    void add_corner(const Vec3& p) {
        // -0.0 + 0.0 == +0.0, so both zeros map to the same key.
        const Vec3 key{p.x + 0.0, p.y + 0.0, p.z + 0.0};
        auto it = lookup_.find(key);
        Index idx;
        if (it == lookup_.end()) {
            idx = mesh_.add_vertex(key);
            lookup_.emplace(key, idx);
        } else {
            idx = it->second;
        }
        corner_[count_++ % 3] = idx;
        if (count_ % 3 == 0) {
            mesh_.add_face(corner_[0], corner_[1], corner_[2]);
        }
    }

    void reserve(std::size_t triangles) {
        mesh_.reserve(triangles / 2 + 3, triangles);
        lookup_.reserve(triangles / 2 + 3);
    }

    Mesh take() { return std::move(mesh_); }

private:
    struct KeyHash {
        std::size_t operator()(const Vec3& v) const noexcept {
            const std::hash<double> h;
            std::size_t seed = h(v.x);
            seed ^= h(v.y) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
            seed ^= h(v.z) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
            return seed;
        }
    };

    Mesh mesh_;
    std::unordered_map<Vec3, Index, KeyHash> lookup_;
    Index corner_[3] = {0, 0, 0};
    std::size_t count_ = 0;
};

// --- binary ------------------------------------------------------------------

Mesh parse_binary(const std::string& data) {
    const auto* bytes = reinterpret_cast<const unsigned char*>(data.data());
    const std::uint32_t n = read_u32_le(bytes + kHeaderSize);
    const std::size_t expected = kHeaderSize + 4 + kTriangleRecordSize * std::size_t{n};
    if (data.size() != expected) {
        throw ParseError("binary STL header declares " + std::to_string(n) + " triangles (" +
                         std::to_string(expected) + " bytes) but the file has " +
                         std::to_string(data.size()) + " bytes");
    }
    SoupBuilder builder;
    builder.reserve(n);
    const unsigned char* rec = bytes + kHeaderSize + 4;
    for (std::uint32_t t = 0; t < n; ++t, rec += kTriangleRecordSize) {
        // Skip the stored facet normal (first 12 bytes); it is recomputed when needed.
        for (int c = 0; c < 3; ++c) {
            const unsigned char* v = rec + 12 + 12 * c;
            const Vec3 p{read_f32_le(v), read_f32_le(v + 4), read_f32_le(v + 8)};
            if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) {
                throw ParseError("binary STL triangle " + std::to_string(t) +
                                 " has a non-finite coordinate");
            }
            builder.add_corner(p);
        }
    }
    return builder.take();
}

// --- ASCII -------------------------------------------------------------------

Mesh parse_ascii(const std::string& data) {
    SoupBuilder builder;
    const char* p = data.c_str();
    const char* const end = p + data.size();
    std::size_t line_no = 1;
    int corners_in_loop = -1; // -1 means "not inside outer loop / endloop"
    bool saw_solid = false;

    auto skip_ws = [&]() {
        while (p < end && (detail::is_space(*p) || *p == '\n')) {
            if (*p == '\n') {
                ++line_no;
            }
            ++p;
        }
    };
    auto next_token = [&]() {
        skip_ws();
        const char* start = p;
        while (p < end && !detail::is_space(*p) && *p != '\n') {
            ++p;
        }
        return std::string(start, p);
    };
    auto next_number = [&](const char* what) {
        skip_ws();
        char* stop = nullptr;
        const double v = std::strtod(p, &stop);
        if (stop == p || (stop < end && !detail::is_space(*stop) && *stop != '\n')) {
            throw ParseError(std::string("invalid number for ") + what, line_no);
        }
        if (!std::isfinite(v)) {
            throw ParseError(std::string("non-finite value for ") + what, line_no);
        }
        p = stop;
        return v;
    };
    auto skip_rest_of_line = [&]() {
        while (p < end && *p != '\n') {
            ++p;
        }
    };

    while (true) {
        const std::string tok = next_token();
        if (tok.empty()) {
            break;
        }
        if (tok == "solid" || tok == "endsolid") {
            saw_solid = true;
            skip_rest_of_line(); // optional solid name
        } else if (tok == "facet") {
            if (next_token() != "normal") {
                throw ParseError("expected 'normal' after 'facet'", line_no);
            }
            next_number("normal x");
            next_number("normal y");
            next_number("normal z");
        } else if (tok == "outer") {
            if (next_token() != "loop") {
                throw ParseError("expected 'loop' after 'outer'", line_no);
            }
            corners_in_loop = 0;
        } else if (tok == "vertex") {
            if (corners_in_loop < 0) {
                throw ParseError("'vertex' outside of 'outer loop'", line_no);
            }
            if (corners_in_loop == 3) {
                throw ParseError("facet has more than 3 vertices", line_no);
            }
            const double x = next_number("vertex x");
            const double y = next_number("vertex y");
            const double z = next_number("vertex z");
            builder.add_corner({x, y, z});
            ++corners_in_loop;
        } else if (tok == "endloop") {
            if (corners_in_loop != 3) {
                throw ParseError("facet has " + std::to_string(std::max(corners_in_loop, 0)) +
                                     " vertices, expected 3",
                                 line_no);
            }
            corners_in_loop = -1;
        } else if (tok == "endfacet") {
            // nothing to do
        } else {
            throw ParseError("unexpected token '" + tok + "' in ASCII STL", line_no);
        }
    }
    if (!saw_solid) {
        throw ParseError("ASCII STL must start with 'solid'");
    }
    if (corners_in_loop >= 0) {
        throw ParseError("unexpected end of file inside a facet", line_no);
    }
    return builder.take();
}

bool starts_with_solid(const std::string& data) {
    std::size_t i = 0;
    while (i < data.size() && (detail::is_space(data[i]) || data[i] == '\n')) {
        ++i;
    }
    return data.compare(i, 5, "solid") == 0;
}

} // namespace

Mesh read_stl(std::istream& in) {
    const std::string data = detail::read_all(in);
    // Binary files may also begin with "solid" (some exporters do this), so the
    // size check is the reliable test: 84 + 50 * n bytes.
    if (data.size() >= kHeaderSize + 4) {
        const auto* bytes = reinterpret_cast<const unsigned char*>(data.data());
        const std::uint32_t n = read_u32_le(bytes + kHeaderSize);
        if (data.size() == kHeaderSize + 4 + kTriangleRecordSize * std::size_t{n}) {
            return parse_binary(data);
        }
    }
    if (starts_with_solid(data)) {
        return parse_ascii(data);
    }
    if (data.size() < kHeaderSize + 4) {
        throw ParseError("file is too small to be a binary STL (" + std::to_string(data.size()) +
                         " bytes) and is not ASCII STL");
    }
    return parse_binary(data); // reports the size mismatch
}

void write_stl(std::ostream& out, const Mesh& mesh, StlFormat format) {
    if (mesh.num_faces() > std::numeric_limits<std::uint32_t>::max()) {
        throw MeshError("too many faces for binary STL");
    }
    const auto& V = mesh.vertices();
    if (format == StlFormat::Binary) {
        char header[kHeaderSize];
        std::memset(header, ' ', sizeof(header));
        const char tag[] = "meshkit binary STL"; // must not start with "solid"
        std::memcpy(header, tag, sizeof(tag) - 1);
        out.write(header, sizeof(header));
        write_u32_le(out, static_cast<std::uint32_t>(mesh.num_faces()));
        for (const Triangle& t : mesh.faces()) {
            const Vec3 n = normalized(cross(V[t[1]] - V[t[0]], V[t[2]] - V[t[0]]));
            write_f32_le(out, n.x);
            write_f32_le(out, n.y);
            write_f32_le(out, n.z);
            for (Index v : t) {
                write_f32_le(out, V[v].x);
                write_f32_le(out, V[v].y);
                write_f32_le(out, V[v].z);
            }
            out.write("\0\0", 2); // attribute byte count
        }
        return;
    }

    char buf[160];
    out << "solid meshkit\n";
    for (const Triangle& t : mesh.faces()) {
        const Vec3 n = normalized(cross(V[t[1]] - V[t[0]], V[t[2]] - V[t[0]]));
        int len = std::snprintf(buf, sizeof(buf), "  facet normal %.9g %.9g %.9g\n    outer loop\n",
                                n.x, n.y, n.z);
        out.write(buf, len);
        for (Index v : t) {
            len = std::snprintf(buf, sizeof(buf), "      vertex %.9g %.9g %.9g\n", V[v].x, V[v].y,
                                V[v].z);
            out.write(buf, len);
        }
        out << "    endloop\n  endfacet\n";
    }
    out << "endsolid meshkit\n";
}

Mesh load_stl(const std::string& path) {
    std::ifstream in = detail::open_for_reading(path);
    return read_stl(in);
}

void save_stl(const std::string& path, const Mesh& mesh, StlFormat format) {
    std::ofstream out = detail::open_for_writing(path);
    write_stl(out, mesh, format);
    detail::check_written(out, path);
}

} // namespace meshkit
