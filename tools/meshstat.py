#!/usr/bin/env python3
"""Independent mesh statistics for cross-checking solidmesh output.

This is a separate, deliberately simple implementation in pure Python. It
reads OBJ, OFF and STL (ASCII or binary), merges exactly coincident STL
corners, and reports counts, edge topology, signed volume and area. The test
suite uses it to confirm that files written by the solidmesh command hold
what the command says they hold, without trusting the C++ reader.

usage: python3 tools/meshstat.py FILE [FILE...]     (prints one JSON object per file)
"""

import json
import math
import struct
import sys


class MeshError(Exception):
    pass


def _fan(indices):
    return [(indices[0], indices[k], indices[k + 1]) for k in range(1, len(indices) - 1)]


def read_obj(text):
    verts, faces = [], []
    for raw in text.splitlines():
        parts = raw.split()
        if not parts or parts[0].startswith("#"):
            continue
        if parts[0] == "v":
            verts.append(tuple(float(p) for p in parts[1:4]))
        elif parts[0] == "f":
            idx = []
            for p in parts[1:]:
                i = int(p.split("/")[0])
                idx.append(i - 1 if i > 0 else len(verts) + i)
            faces += _fan(idx)
    return verts, faces


def read_off(text):
    tokens = []
    for raw in text.splitlines():
        raw = raw.split("#", 1)[0]
        tokens += raw.split()
    if not tokens or not tokens[0].startswith("OFF"):
        raise MeshError("not an OFF file")
    nv, nf = int(tokens[1]), int(tokens[2])
    pos = 4
    verts = []
    for _ in range(nv):
        verts.append(tuple(float(t) for t in tokens[pos:pos + 3]))
        pos += 3
    faces = []
    for _ in range(nf):
        n = int(tokens[pos])
        faces += _fan([int(t) for t in tokens[pos + 1:pos + 1 + n]])
        pos += 1 + n
    return verts, faces


def read_stl(data):
    if len(data) >= 84:
        (n,) = struct.unpack_from("<I", data, 80)
        if 84 + 50 * n == len(data):
            corners = []
            for t in range(n):
                vals = struct.unpack_from("<12f", data, 84 + 50 * t)
                corners += [tuple(vals[3 + 3 * k:6 + 3 * k]) for k in range(3)]
            return _weld(corners)
    text = data.decode("ascii", errors="replace")
    corners = []
    tokens = text.split()
    for i, tok in enumerate(tokens):
        if tok == "vertex":
            corners.append(tuple(float(x) for x in tokens[i + 1:i + 4]))
    if len(corners) % 3:
        raise MeshError("ASCII STL corner count is not a multiple of three")
    return _weld(corners)


def _weld(corners):
    index, verts, faces = {}, [], []
    tri = []
    for p in corners:
        key = tuple(0.0 if c == 0 else c for c in p)
        if key not in index:
            index[key] = len(verts)
            verts.append(key)
        tri.append(index[key])
        if len(tri) == 3:
            faces.append(tuple(tri))
            tri = []
    return verts, faces


def read_mesh(path):
    with open(path, "rb") as f:
        data = f.read()
    lower = path.lower()
    if lower.endswith(".stl"):
        return read_stl(data)
    text = data.decode("utf-8", errors="replace")
    if lower.endswith(".off") or text.lstrip().startswith("OFF"):
        return read_off(text)
    return read_obj(text)


def stats(verts, faces):
    directed = {}
    for f in faces:
        for k in range(3):
            a, b = f[k], f[(k + 1) % 3]
            directed[(a, b)] = directed.get((a, b), 0) + 1
    undirected = {}
    for (a, b), n in directed.items():
        key = (min(a, b), max(a, b))
        undirected[key] = undirected.get(key, 0) + n
    boundary = sum(1 for n in undirected.values() if n == 1)
    nonmanifold = sum(1 for n in undirected.values() if n > 2)
    # An edge with two faces is misoriented when both traverse it the same way.
    misoriented = sum(1 for (a, b), n in undirected.items()
                      if n == 2 and (directed.get((a, b), 0) == 2 or directed.get((b, a), 0) == 2))
    used = set(i for f in faces for i in f)
    # Volume about the bounding box center; plain sums are fine at test sizes.
    if verts:
        lo = [min(v[i] for v in verts) for i in range(3)]
        hi = [max(v[i] for v in verts) for i in range(3)]
        c = [(lo[i] + hi[i]) / 2.0 for i in range(3)]
    else:
        lo = hi = c = [0.0, 0.0, 0.0]
    volume = 0.0
    area = 0.0
    for f in faces:
        a = [verts[f[0]][i] - c[i] for i in range(3)]
        b = [verts[f[1]][i] - c[i] for i in range(3)]
        d = [verts[f[2]][i] - c[i] for i in range(3)]
        volume += (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) +
                   a[2] * (b[0] * d[1] - b[1] * d[0])) / 6.0
        u = [b[i] - a[i] for i in range(3)]
        w = [d[i] - a[i] for i in range(3)]
        n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
        area += math.sqrt(sum(x * x for x in n)) / 2.0
    return {
        "vertices": len(verts),
        "used_vertices": len(used),
        "faces": len(faces),
        "edges": len(undirected),
        "boundary_edges": boundary,
        "nonmanifold_edges": nonmanifold,
        "misoriented_edges": misoriented,
        "euler": len(used) - len(undirected) + len(faces),
        "closed": boundary == 0 and nonmanifold == 0 and len(faces) > 0,
        "volume": volume,
        "area": area,
        "min": lo,
        "max": hi,
    }


def mesh_stats(path):
    verts, faces = read_mesh(path)
    return stats(verts, faces)


def main(argv):
    if len(argv) < 2:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    for path in argv[1:]:
        result = mesh_stats(path)
        result["file"] = path
        print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
