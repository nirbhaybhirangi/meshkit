#include "meshkit/io.hpp"

#include "meshkit/error.hpp"

#include <cctype>
#include <string>

namespace meshkit {

std::string file_extension(const std::string& path) {
    const std::size_t slash = path.find_last_of("/\\");
    const std::size_t dot = path.find_last_of('.');
    if (dot == std::string::npos || (slash != std::string::npos && dot < slash)) {
        return "";
    }
    std::string ext = path.substr(dot);
    for (char& c : ext) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return ext;
}

Mesh load_mesh(const std::string& path) {
    const std::string ext = file_extension(path);
    if (ext == ".obj") {
        return load_obj(path);
    }
    if (ext == ".stl") {
        return load_stl(path);
    }
    throw IoError("unsupported file extension '" + ext + "' for '" + path +
                  "' (expected .obj or .stl)");
}

void save_mesh(const std::string& path, const Mesh& mesh, StlFormat stl_format) {
    const std::string ext = file_extension(path);
    if (ext == ".obj") {
        save_obj(path, mesh);
    } else if (ext == ".stl") {
        save_stl(path, mesh, stl_format);
    } else {
        throw IoError("unsupported file extension '" + ext + "' for '" + path +
                      "' (expected .obj or .stl)");
    }
}

} // namespace meshkit
