#include "meshkit/error.hpp"
#include "meshkit/io.hpp"

#include <gtest/gtest.h>

#include <cstdio>
#include <sstream>
#include <string>

using namespace meshkit;

namespace {

// Coordinates are exactly representable as float, so binary STL is lossless.
Mesh tetrahedron() {
    return Mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1.5}},
                {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}});
}

// STL is a triangle soup, so vertex numbering may change; compare face corners.
void expect_same_geometry(const Mesh& a, const Mesh& b) {
    ASSERT_EQ(a.num_faces(), b.num_faces());
    for (Index f = 0; f < a.num_faces(); ++f) {
        for (int k = 0; k < 3; ++k) {
            EXPECT_EQ(a.vertex(a.face(f)[k]), b.vertex(b.face(f)[k])) << "face " << f;
        }
    }
}

Mesh round_trip(const Mesh& m, StlFormat format) {
    std::stringstream buf(std::ios::in | std::ios::out | std::ios::binary);
    write_stl(buf, m, format);
    return read_stl(buf);
}

} // namespace

TEST(StlIO, BinaryRoundTripMergesSharedVertices) {
    const Mesh m = tetrahedron();
    const Mesh r = round_trip(m, StlFormat::Binary);
    // 12 triangle corners collapse back to 4 shared vertices.
    EXPECT_EQ(r.num_vertices(), 4u);
    expect_same_geometry(r, m);
}

TEST(StlIO, AsciiRoundTrip) {
    const Mesh m = tetrahedron();
    const Mesh r = round_trip(m, StlFormat::Ascii);
    EXPECT_EQ(r.num_vertices(), 4u);
    expect_same_geometry(r, m);
}

TEST(StlIO, BinaryLayoutIsLittleEndian) {
    std::ostringstream out(std::ios::binary);
    write_stl(out, tetrahedron(), StlFormat::Binary);
    const std::string bytes = out.str();
    ASSERT_EQ(bytes.size(), 84u + 50u * 4u);
    // Triangle count (4) is stored little-endian right after the 80-byte header.
    EXPECT_EQ(static_cast<unsigned char>(bytes[80]), 4u);
    EXPECT_EQ(bytes[81], 0);
    EXPECT_EQ(bytes[82], 0);
    EXPECT_EQ(bytes[83], 0);
    // First vertex of the second triangle is (0,0,0); its successor (1,0,0)
    // starts with x = 1.0f = 0x3F800000 -> bytes 00 00 80 3F.
    const std::size_t x_of_v1 = 84 + 50 + 12 + 12;
    EXPECT_EQ(static_cast<unsigned char>(bytes[x_of_v1 + 2]), 0x80u);
    EXPECT_EQ(static_cast<unsigned char>(bytes[x_of_v1 + 3]), 0x3Fu);
}

TEST(StlIO, BinaryWithSolidHeaderIsDetectedBySize) {
    std::ostringstream out(std::ios::binary);
    write_stl(out, tetrahedron(), StlFormat::Binary);
    std::string bytes = out.str();
    bytes.replace(0, 5, "solid"); // some exporters write this into binary headers
    std::istringstream in(bytes, std::ios::binary);
    EXPECT_EQ(read_stl(in).num_faces(), 4u);
}

TEST(StlIO, TruncatedBinaryThrows) {
    std::ostringstream out(std::ios::binary);
    write_stl(out, tetrahedron(), StlFormat::Binary);
    const std::string bytes = out.str();
    std::istringstream in(bytes.substr(0, bytes.size() - 7), std::ios::binary);
    EXPECT_THROW(read_stl(in), ParseError);

    std::istringstream tiny("abc");
    EXPECT_THROW(read_stl(tiny), ParseError);
}

TEST(StlIO, MalformedAsciiThrowsWithLine) {
    const std::string two_vertices = "solid x\n"
                                     "facet normal 0 0 1\n"
                                     "outer loop\n"
                                     "vertex 0 0 0\n"
                                     "vertex 1 0 0\n"
                                     "endloop\n"
                                     "endfacet\n"
                                     "endsolid x\n";
    std::istringstream in1(two_vertices);
    try {
        read_stl(in1);
        FAIL() << "expected ParseError";
    } catch (const ParseError& e) {
        EXPECT_EQ(e.line(), 6u);
    }

    std::istringstream in2("solid x\nfacet normal 0 0 1\nouter loop\nvertex 0 zero 0\n");
    EXPECT_THROW(read_stl(in2), ParseError);

    std::istringstream in3("solid x\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\n");
    EXPECT_THROW(read_stl(in3), ParseError); // unexpected end of file
}

TEST(MeshIO, DispatchesOnExtension) {
    const std::string path = "meshkit_test_dispatch.STL";
    save_mesh(path, tetrahedron(), StlFormat::Ascii);
    const Mesh r = load_mesh(path);
    std::remove(path.c_str());
    EXPECT_EQ(r.num_faces(), 4u);

    EXPECT_EQ(file_extension("dir.v2/model.OBJ"), ".obj");
    EXPECT_EQ(file_extension("dir.v2/model"), "");
    EXPECT_THROW(load_mesh("model.ply"), IoError);
    EXPECT_THROW(save_mesh("model.ply", tetrahedron()), IoError);
}
