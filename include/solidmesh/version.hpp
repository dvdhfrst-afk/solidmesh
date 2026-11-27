// Library version.
#ifndef SOLIDMESH_VERSION_HPP
#define SOLIDMESH_VERSION_HPP

#define SOLIDMESH_VERSION_MAJOR 0
#define SOLIDMESH_VERSION_MINOR 9
#define SOLIDMESH_VERSION_PATCH 2
#define SOLIDMESH_VERSION_STRING "0.9.2"

namespace solidmesh {

inline const char* version() { return SOLIDMESH_VERSION_STRING; }

}  // namespace solidmesh

#endif
