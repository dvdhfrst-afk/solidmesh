# Changelog

## 0.9.2

- `compare` takes `--max-volume-change` alongside `--max-distance`, so a
  script can gate on both.
- Cut-triangle points that come out of order along an edge after rounding
  are refused instead of producing a folded triangulation.
- `check` writes "non-manifold vertices", not "vertexs".

## 0.9.1

- Binary STL errors count triangles from 1, matching what viewers show.
- `info` reports how many polygons were split into triangles.
- The STL reader decides binary or ASCII by file size first, so binary
  files whose header starts with `solid` read correctly.

## 0.9.0

- `boolean` command and library function: union, intersection and
  difference for operands in general position, refusing touching inputs
  with exit status 5.
- Constrained triangulation of cut faces.
- `merge` command.

## 0.8.0

- Exact self-intersection search in `check`, using the BVH and exact
  triangle-pair tests; folded neighbors are caught too.
- Inside-out shells are reported, except cavities enclosed by another shell.
- `compare` command: sampled surface distances with a fixed seed.

## 0.7.0

- Mass properties: covariance and inertia about the centroid and origin,
  principal moments by Jacobi rotations.
- `mass` command with `--density`.

## 0.6.0

- OFF reading and writing.
- Shortest round-trip number formatting in every text format.
- Vertex welding with a tolerance on import.

## 0.5.0

- First release of the command: `info`, `check`, `convert`, `make` and
  `transform`.
