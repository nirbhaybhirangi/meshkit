#include "meshkit/error.hpp"
#include "meshkit/mesh.hpp"

#include <gtest/gtest.h>

using namespace meshkit;

TEST(Mesh, AddVertexAndFaceReturnIndices) {
    Mesh m;
    EXPECT_EQ(m.add_vertex({0, 0, 0}), 0u);
    EXPECT_EQ(m.add_vertex({1, 0, 0}), 1u);
    EXPECT_EQ(m.add_vertex({0, 1, 0}), 2u);
    EXPECT_EQ(m.add_face(0, 1, 2), 0u);
    EXPECT_EQ(m.num_vertices(), 3u);
    EXPECT_EQ(m.num_faces(), 1u);
    EXPECT_NO_THROW(m.validate());
}

TEST(Mesh, ValidateRejectsOutOfRangeIndex) {
    Mesh m({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 1, 7}});
    EXPECT_THROW(m.validate(), MeshError);
}

TEST(Mesh, RemoveDegenerateAndUnreferenced) {
    Mesh m({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {5, 5, 5}, {0, 0, 1}},
           {{0, 1, 2}, {0, 0, 2}, {0, 4, 1}});
    EXPECT_EQ(m.remove_degenerate_faces(), 1u);
    EXPECT_EQ(m.remove_unreferenced_vertices(), 1u); // vertex 3 is unused
    ASSERT_EQ(m.num_vertices(), 4u);
    EXPECT_EQ(m.vertex(3), Vec3(0, 0, 1));
    EXPECT_EQ(m.face(1), (Triangle{0, 3, 1}));
}
