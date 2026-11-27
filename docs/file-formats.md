# File formats

solidmesh reads and writes Wavefront OBJ, OFF and STL in both its ASCII and
binary forms. The format is chosen from the file extension (`.obj`, `.off`,
`.stl`) and the contents; `--format` overrides it.

## Reading

| | OBJ | OFF | STL ASCII | STL binary |
|---|---|---|---|---|
| vertices | `v x y z` (extra values ignored) | header counts | per facet | per facet |
| faces | `f` with `i`, `i/t`, `i//n`, `i/t/n`; negative indices count back from the last vertex | count then indices | three `vertex` lines | 50-byte records |
| polygons | split into a fan from the first corner | same | not allowed | not allowed |
| ignored | `vt`, `vn`, `vp`, `g`, `o`, `s`, `usemtl`, `mtllib`; `l` and `p` with a warning | colors after the indices | facet normals | normals, attribute bytes |

Details:

- Line endings may be LF, CRLF or CR. Comments start with `#` in OBJ and
  OFF.
- Numbers are parsed with `strtod`. Non-finite values (`nan`, `inf`) are
  errors.
- Polygons are split into a fan from their first corner. That is correct for
  convex polygons and for any polygon that is star-shaped from its first
  corner; exporters almost always write such polygons. Non-convex polygons
  that are not will produce folded triangles, which `check` reports as
  self-intersections.
- OBJ unknown statements produce one warning naming the first such line.
- **Welding STL.** STL repeats each corner for every triangle that uses it.
  On import, corners at exactly the same position (with `-0` equal to `0`)
  are merged so the result is an indexed mesh with shared vertices; a cube
  comes back with 8 vertices, not 36. `--no-weld` keeps the corners apart.
- **Welding with a tolerance.** `--weld-tol T` additionally merges vertices
  closer than `T`, in every format. Merging is greedy in file order: each
  vertex joins the earliest kept vertex within `T`. Faces that end up with a
  repeated vertex are dropped and counted.
- **Telling STL kinds apart.** Many binary files start with the word
  `solid`, so the header is not trusted. A file is binary when its size is
  exactly `84 + 50 n` bytes, where `n` is the triangle count stored at byte
  80. Otherwise it is ASCII if it starts with `solid`. A binary file with
  extra bytes after the last triangle is read with a warning; one that is
  short is an error.
- Several `solid ... endsolid` blocks in one ASCII file are read into one
  mesh; the first block's name is kept.

Errors name the file and line: `part.obj:12: bad face index '7/x'`.

## Writing

- **OBJ and OFF** write every coordinate with the shortest decimal form, at
  15 to 17 significant digits, that reads back to the same double. Writing
  a mesh and reading it back gives identical coordinates and faces.
- **ASCII STL** writes the same digits, with unit facet normals computed
  from the triangles.
- **Binary STL** stores 32-bit floats, so coordinates are rounded to about 7
  significant digits. The header is `binary STL <name>` padded with spaces;
  it never starts with `solid`, so no reader takes it for ASCII.
- The STL solid name defaults to `solidmesh` and is set with `--name`.
- Output is deterministic: the same mesh always gives the same bytes.

## Round trips

| path | what survives |
|---|---|
| OBJ to OBJ, OFF to OFF | everything, byte for byte |
| OBJ to OFF to OBJ | vertex order, faces, exact coordinates |
| OBJ to ASCII STL to OBJ | exact coordinates and faces; vertex order follows the triangles |
| anything to binary STL | positions rounded to float; reading the result again changes nothing |

The tests run every one of these paths, and check the files with an
independent Python reader (`tools/meshstat.py`) as well as with solidmesh
itself.
