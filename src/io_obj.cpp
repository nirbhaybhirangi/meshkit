#include "meshkit/error.hpp"
#include "meshkit/io.hpp"

#include "io_common.hpp"

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <istream>
#include <ostream>
#include <string>
#include <vector>

namespace meshkit {
namespace {

/// Cursor over one line of an OBJ file. The underlying buffer is a
/// std::string, so it is always null-terminated and strtod/strtol are safe.
class LineCursor {
public:
    LineCursor(const char* begin, const char* end, std::size_t line_no)
        : p_(begin), end_(end), line_(line_no) {}

    void skip_spaces() {
        while (p_ < end_ && detail::is_space(*p_)) {
            ++p_;
        }
    }

    bool at_end() {
        skip_spaces();
        return p_ >= end_ || *p_ == '#';
    }

    std::string keyword() {
        skip_spaces();
        const char* start = p_;
        while (p_ < end_ && !detail::is_space(*p_)) {
            ++p_;
        }
        return std::string(start, p_);
    }

    double number(const char* what) {
        if (at_end()) {
            fail(std::string("expected ") + what);
        }
        char* stop = nullptr;
        errno = 0;
        const double value = std::strtod(p_, &stop);
        if (stop == p_ || stop > end_ || (stop < end_ && !detail::is_space(*stop))) {
            fail(std::string("invalid number for ") + what);
        }
        if (!std::isfinite(value)) {
            fail(std::string("non-finite value for ") + what);
        }
        p_ = stop;
        return value;
    }

    /// Parses one face corner such as "7", "7/2", "7//3" or "-1/2/3" and
    /// returns the vertex part. The texture and normal parts are skipped.
    long corner_vertex() {
        char* stop = nullptr;
        errno = 0;
        const long value = std::strtol(p_, &stop, 10);
        if (stop == p_ || errno == ERANGE) {
            fail("invalid face index");
        }
        p_ = stop;
        if (p_ < end_ && *p_ == '/') {
            // Skip "/vt", "//vn" or "/vt/vn".
            while (p_ < end_ && !detail::is_space(*p_)) {
                if (*p_ != '/' && *p_ != '-' && (*p_ < '0' || *p_ > '9')) {
                    fail("invalid face index");
                }
                ++p_;
            }
        } else if (p_ < end_ && !detail::is_space(*p_) && *p_ != '#') {
            fail("invalid face index");
        }
        return value;
    }

    [[noreturn]] void fail(const std::string& message) const { throw ParseError(message, line_); }

private:
    const char* p_;
    const char* end_;
    std::size_t line_;
};

} // namespace

Mesh read_obj(std::istream& in) {
    const std::string data = detail::read_all(in);
    Mesh mesh;
    std::vector<Index> polygon;

    const char* p = data.c_str();
    const char* const end = p + data.size();
    std::size_t line_no = 0;

    while (p < end) {
        const char* eol =
            static_cast<const char*>(std::memchr(p, '\n', static_cast<std::size_t>(end - p)));
        if (eol == nullptr) {
            eol = end;
        }
        ++line_no;
        LineCursor cur(p, eol, line_no);
        p = eol + 1;

        if (cur.at_end()) {
            continue; // blank line or comment
        }
        const std::string kw = cur.keyword();

        if (kw == "v") {
            const double x = cur.number("x coordinate");
            const double y = cur.number("y coordinate");
            const double z = cur.number("z coordinate");
            // An optional w component (and vertex colours) may follow; ignore them.
            mesh.add_vertex({x, y, z});
        } else if (kw == "f") {
            polygon.clear();
            const long n = static_cast<long>(mesh.num_vertices());
            while (!cur.at_end()) {
                const long raw = cur.corner_vertex();
                long idx = 0;
                if (raw > 0) {
                    idx = raw - 1;
                } else if (raw < 0) {
                    idx = n + raw; // -1 is the most recently defined vertex
                } else {
                    cur.fail("face index 0 is invalid (OBJ indices start at 1)");
                }
                if (idx < 0 || idx >= n) {
                    cur.fail("face index " + std::to_string(raw) + " is out of range (" +
                             std::to_string(n) + " vertices defined so far)");
                }
                polygon.push_back(static_cast<Index>(idx));
            }
            if (polygon.size() < 3) {
                cur.fail("face needs at least 3 vertices, got " + std::to_string(polygon.size()));
            }
            // Fan triangulation: (0, i, i + 1).
            for (std::size_t i = 1; i + 1 < polygon.size(); ++i) {
                mesh.add_face(polygon[0], polygon[i], polygon[i + 1]);
            }
        }
        // vt, vn, vp, g, o, s, l, usemtl, mtllib and unknown records are ignored.
    }
    return mesh;
}

void write_obj(std::ostream& out, const Mesh& mesh, int precision) {
    if (precision < 1 || precision > 17) {
        throw MeshError("OBJ precision must be in [1, 17]");
    }
    out << "# meshkit OBJ export\n";
    out << "# vertices " << mesh.num_vertices() << ", faces " << mesh.num_faces() << '\n';
    char buf[128];
    for (const Vec3& v : mesh.vertices()) {
        const int len = std::snprintf(buf, sizeof(buf), "v %.*g %.*g %.*g\n", precision, v.x,
                                      precision, v.y, precision, v.z);
        out.write(buf, len);
    }
    for (const Triangle& t : mesh.faces()) {
        const int len = std::snprintf(
            buf, sizeof(buf), "f %lu %lu %lu\n", static_cast<unsigned long>(t[0]) + 1,
            static_cast<unsigned long>(t[1]) + 1, static_cast<unsigned long>(t[2]) + 1);
        out.write(buf, len);
    }
}

Mesh load_obj(const std::string& path) {
    std::ifstream in = detail::open_for_reading(path);
    return read_obj(in);
}

void save_obj(const std::string& path, const Mesh& mesh, int precision) {
    std::ofstream out = detail::open_for_writing(path);
    write_obj(out, mesh, precision);
    detail::check_written(out, path);
}

} // namespace meshkit
