#include "meshkit/error.hpp"
#include "meshkit/io.hpp"

#include <gtest/gtest.h>

#include <sstream>
#include <string>

using namespace meshkit;

namespace {

Mesh parse(const std::string& text) {
    std::istringstream in(text);
    return read_obj(in);
}

std::size_t error_line(const std::string& text) {
    try {
        parse(text);
    } catch (const ParseError& e) {
        return e.line();
    }
    ADD_FAILURE() << "expected ParseError for:\n" << text;
    return 0;
}

Mesh unit_tetrahedron() {
    return Mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
                {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {1, 2, 3}});
}

} // namespace

TEST(ObjIO, ParsesVerticesAndTriangles) {
    const Mesh m = parse("# comment\n"
                         "v 0 0 0\n"
                         "v 1 0 0\n"
                         "v 0 1 0\n"
                         "f 1 2 3\n");
    ASSERT_EQ(m.num_vertices(), 3u);
    ASSERT_EQ(m.num_faces(), 1u);
    EXPECT_EQ(m.vertex(1), Vec3(1, 0, 0));
    EXPECT_EQ(m.face(0), (Triangle{0, 1, 2}));
}

TEST(ObjIO, IgnoresTexcoordsNormalsAndGroups) {
    const Mesh m = parse("mtllib scene.mtl\n"
                         "o thing\n"
                         "v 0 0 0\nv 1 0 0\nv 1 1 0\n"
                         "vt 0 0\nvt 1 0\nvt 1 1\n"
                         "vn 0 0 1\n"
                         "g grp\nusemtl red\ns off\n"
                         "f 1/1/1 2/2/1 3/3/1\n"
                         "f 1//1 2//1 3//1\n");
    ASSERT_EQ(m.num_faces(), 2u);
    EXPECT_EQ(m.face(1), (Triangle{0, 1, 2}));
}

TEST(ObjIO, TriangulatesPolygonsAsFan) {
    const Mesh m = parse("v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv -1 0.5 0\n"
                         "f 1 2 3 4 5\n");
    ASSERT_EQ(m.num_faces(), 3u);
    EXPECT_EQ(m.face(0), (Triangle{0, 1, 2}));
    EXPECT_EQ(m.face(1), (Triangle{0, 2, 3}));
    EXPECT_EQ(m.face(2), (Triangle{0, 3, 4}));
}

TEST(ObjIO, SupportsNegativeIndicesAndCrlf) {
    const Mesh m = parse("v 0 0 0\r\nv 1 0 0\r\nv 0 1 0\r\nf -3 -2 -1\r\n");
    ASSERT_EQ(m.num_faces(), 1u);
    EXPECT_EQ(m.face(0), (Triangle{0, 1, 2}));
}

TEST(ObjIO, RoundTripIsExactWithFullPrecision) {
    Mesh original = unit_tetrahedron();
    original.vertices()[3] = {0.1, -2.5e-7, 1.0 / 3.0};
    std::stringstream buf;
    write_obj(buf, original, 17);
    const Mesh loaded = read_obj(buf);
    EXPECT_EQ(loaded.vertices(), original.vertices());
    EXPECT_EQ(loaded.faces(), original.faces());
}

TEST(ObjIO, RejectsMalformedVertex) {
    EXPECT_EQ(error_line("v 0 0 0\nv 1 abc 0\n"), 2u);
    EXPECT_EQ(error_line("v 1 2\n"), 1u);
    EXPECT_EQ(error_line("v 1 2 nan\n"), 1u);
}

TEST(ObjIO, RejectsBadFaceIndices) {
    const std::string verts = "v 0 0 0\nv 1 0 0\nv 0 1 0\n";
    EXPECT_EQ(error_line(verts + "f 1 2 4\n"), 4u);  // out of range
    EXPECT_EQ(error_line(verts + "f 0 1 2\n"), 4u);  // OBJ is 1-based
    EXPECT_EQ(error_line(verts + "f 1 2\n"), 4u);    // too few corners
    EXPECT_EQ(error_line(verts + "f 1 x 3\n"), 4u);  // not a number
    EXPECT_EQ(error_line(verts + "f -4 1 2\n"), 4u); // relative index before start
}

TEST(ObjIO, MissingFileThrowsIoError) {
    EXPECT_THROW(load_obj("this/file/does/not/exist.obj"), IoError);
}
