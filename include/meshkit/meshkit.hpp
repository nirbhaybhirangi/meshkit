#pragma once

// Umbrella header: includes the whole public API.

#include "meshkit/error.hpp"
#include "meshkit/generators.hpp"
#include "meshkit/geometry.hpp"
#include "meshkit/half_edge.hpp"
#include "meshkit/io.hpp"
#include "meshkit/mesh.hpp"
#include "meshkit/simplify.hpp"
#include "meshkit/smoothing.hpp"
#include "meshkit/spatial_hash.hpp"
#include "meshkit/topology.hpp"
#include "meshkit/union_find.hpp"
#include "meshkit/vec3.hpp"
#include "meshkit/weld.hpp"

namespace meshkit {
constexpr const char* kVersion = "1.0.0";
}
