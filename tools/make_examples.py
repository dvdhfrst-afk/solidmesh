#!/usr/bin/env python3
"""Regenerates the hand-built sample files under examples/.

The curved samples (sphere.stl, torus.obj, peg.stl) are written by the
solidmesh command itself; see examples/README.md for those commands. This
script covers the files whose exact contents matter to the tests and the
documentation: the bracket, the broken meshes, the point sets and the 2D
profiles. Output is deterministic.

usage: python3 tools/make_examples.py [examples-dir]
"""

import math
import os
import sys

HEADER = "# solidmesh sample: {}\n"


def fmt(v):
    """Shortest text that reads back as the same double, without -0."""
    if v == 0:
        return "0"
    for digits in (15, 16, 17):
        s = "%.*g" % (digits, v)
        if float(s) == v:
            return s
    return repr(v)


def write_obj(path, title, vertices, faces=(), lines=(), comments=()):
    with open(path, "w", newline="\n") as f:
        f.write(HEADER.format(title))
        for c in comments:
            f.write("# " + c + "\n")
        for v in vertices:
            f.write("v " + " ".join(fmt(c) for c in v) + "\n")
        for face in faces:
            f.write("f " + " ".join(str(i + 1) for i in face) + "\n")
        for line in lines:
            f.write("l " + " ".join(str(i + 1) for i in line) + "\n")


def write_stl_ascii(path, name, triangles):
    with open(path, "w", newline="\n") as f:
        f.write("solid %s\n" % name)
        for tri in triangles:
            a, b, c = tri
            u = [b[i] - a[i] for i in range(3)]
            w = [c[i] - a[i] for i in range(3)]
            n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
            length = math.sqrt(sum(x * x for x in n)) or 1.0
            f.write("  facet normal %s\n" % " ".join(fmt(x / length) for x in n))
            f.write("    outer loop\n")
            for p in tri:
                f.write("      vertex %s\n" % " ".join(fmt(x) for x in p))
            f.write("    endloop\n  endfacet\n")
        f.write("endsolid %s\n" % name)


# A cube from (0, 0, 0) to (s, s, s): corner i has x = bit 0, y = bit 1, z = bit 2.
def cube(s=20.0, origin=(0.0, 0.0, 0.0)):
    verts = []
    for i in range(8):
        verts.append((origin[0] + s * (i & 1), origin[1] + s * ((i >> 1) & 1), origin[2] + s * ((i >> 2) & 1)))
    # Outward-facing triangles, two per side.
    faces = [
        (0, 2, 3), (0, 3, 1),  # z = 0 (bottom, facing down)
        (4, 5, 7), (4, 7, 6),  # z = s (top)
        (0, 1, 5), (0, 5, 4),  # y = 0
        (2, 6, 7), (2, 7, 3),  # y = s
        (0, 4, 6), (0, 6, 2),  # x = 0
        (1, 3, 7), (1, 7, 5),  # x = s
    ]
    return verts, faces


def flip(face):
    return (face[0], face[2], face[1])


def icosphere(radius, subdivisions):
    t = (1.0 + math.sqrt(5.0)) / 2.0
    verts = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t),
             (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    faces = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4),
             (11, 10, 2), (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8),
             (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]

    def unit(p):
        n = math.sqrt(sum(c * c for c in p))
        return tuple(c / n for c in p)

    verts = [unit(v) for v in verts]
    for _ in range(subdivisions):
        cache = {}

        def mid(a, b):
            key = (min(a, b), max(a, b))
            if key not in cache:
                pa, pb = verts[a], verts[b]
                verts.append(unit(tuple((pa[i] + pb[i]) / 2.0 for i in range(3))))
                cache[key] = len(verts) - 1
            return cache[key]

        new_faces = []
        for a, b, c in faces:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            new_faces += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        faces = new_faces
    return [tuple(radius * c for c in v) for v in verts], faces


def make_bracket(out):
    # L-shaped profile in the xz plane, extruded 30 along y. Each L face is one
    # hexagon and each side a quad, as CAD exporters often write them.
    profile = [(0, 0), (40, 0), (40, 4), (4, 4), (4, 25), (0, 25)]
    depth = 30
    verts = [(x, 0, z) for x, z in profile] + [(x, depth, z) for x, z in profile]
    n = len(profile)
    # Seen from -y the profile runs counterclockwise in (x, z), so the y = 0
    # face lists it in order; the far face lists it backward. Both start at
    # the outer corner (0, 0), from which the whole L is visible, so readers
    # that split polygons into fans get valid triangles.
    faces = [tuple(range(n)), (n,) + tuple(n + i for i in reversed(range(1, n)))]
    for i in range(n):
        j = (i + 1) % n
        faces.append((i, n + i, n + j, j))
    write_obj(os.path.join(out, "bracket.obj"), "L bracket, 40 x 30 x 25 mm, 4 mm walls", verts, faces,
              comments=["profile area 244 mm^2, extruded 30 mm: volume 7320 mm^3"])


def make_cube(out):
    # A 10 mm cube written with quads.
    v = [(0, 0, 0), (10, 0, 0), (10, 10, 0), (0, 10, 0), (0, 0, 10), (10, 0, 10), (10, 10, 10), (0, 10, 10)]
    f = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    write_obj(os.path.join(out, "cube.obj"), "10 mm cube with quad faces", v, f)


def make_broken(out):
    d = os.path.join(out, "broken")
    os.makedirs(d, exist_ok=True)
    verts, faces = cube()

    write_obj(os.path.join(d, "open_box.obj"), "20 mm cube with its top missing", verts, faces[:2] + faces[4:],
              comments=["closing the square hole gives back the 8000 mm^3 cube"])

    flipped = list(faces)
    flipped[10] = flip(flipped[10])
    flipped[11] = flip(flipped[11])
    write_obj(os.path.join(d, "flipped_faces.obj"), "20 mm cube with the x = 20 side facing inward", verts, flipped)

    write_obj(os.path.join(d, "inside_out.obj"), "20 mm cube with every face reversed", verts,
              [flip(f) for f in faces])

    dup = faces + [faces[6]]
    write_obj(os.path.join(d, "duplicate_face.obj"), "20 mm cube with one face listed twice", verts, dup)

    # The y = 0 side uses a point in the middle of its bottom edge; the
    # bottom does not, so that edge is a T-junction.
    tv = verts + [(10.0, 0.0, 0.0)]
    m = 8
    tf = [f for i, f in enumerate(faces) if i not in (4, 5)]
    tf += [(0, m, 4), (m, 5, 4), (m, 1, 5)]
    write_obj(os.path.join(d, "t_junction.obj"), "20 mm cube with a T-junction on its front bottom edge", tv, tf,
              comments=["splitting the bottom face at (10, 0, 0) closes it with volume 8000 mm^3"])

    # Every side has its own four corners: 24 vertices, all edges open.
    sv, sf = [], []
    for i in range(0, 12, 2):
        a, b = faces[i], faces[i + 1]
        corners = []
        for idx in a + b:
            if idx not in corners:
                corners.append(idx)
        base = len(sv)
        sv += [verts[c] for c in corners]
        local = {c: base + k for k, c in enumerate(corners)}
        sf += [tuple(local[c] for c in a), tuple(local[c] for c in b)]
    write_obj(os.path.join(d, "split_vertices.obj"), "20 mm cube whose sides do not share vertices", sv, sf)

    # Two tetrahedra touching at one vertex.
    bv = [(0, 0, 0), (10, 0, 0), (0, 10, 0), (0, 0, 10), (-10, 0, 0), (0, -10, 0), (0, 0, -10)]
    bf = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3), (0, 4, 5), (0, 6, 4), (0, 5, 6), (4, 6, 5)]
    write_obj(os.path.join(d, "bowtie.obj"), "two tetrahedra sharing a single vertex", bv, bf)

    # A fin: one extra triangle hanging off an edge of the cube.
    fv = verts + [(10.0, -15.0, 0.0)]
    write_obj(os.path.join(d, "fin.obj"), "20 mm cube with a triangle sticking out of an edge", fv,
              faces + [(0, 8, 1)])

    # Two overlapping cubes in one file: two shells that cross.
    ov, of = cube()
    v2, f2 = cube(20.0, (7.0, 5.0, 3.0))
    ov = ov + v2
    of = of + [tuple(i + 8 for i in f) for f in f2]
    write_obj(os.path.join(d, "overlap.obj"), "two crossing 20 mm cubes in one file", ov, of)

    # An icosphere with six separate faces removed: six triangular holes.
    iv, ifc = icosphere(10.0, 2)
    removed = []
    used = set()
    for i, f in enumerate(ifc):
        if len(removed) == 6:
            break
        if i % 37 == 0 and not (set(f) & used):
            removed.append(i)
            used |= set(f)
    kept = [f for i, f in enumerate(ifc) if i not in removed]
    write_obj(os.path.join(d, "sphere_holes.obj"), "radius 10 icosphere (320 faces) with six faces missing", iv,
              kept, comments=["removed faces: " + ", ".join(str(i + 1) for i in removed)])

    # A cube in ASCII STL as a sloppy exporter might write it: the corners of
    # the four sides along the top edge are a fraction of a micrometer off,
    # so exact welding leaves cracks. The top face itself is exact.
    def jitter(p, k, j):
        x, y, z = p
        return (x + 1e-4 * ((k + j) % 3 - 1), y + 1e-4 * ((k * j) % 2), z - 2e-4)

    tris = []
    for k, f in enumerate(faces):
        pts = [verts[i] for i in f]
        if k >= 4:
            pts = [jitter(q, k, j) if q[2] > 0 else q for j, q in enumerate(pts)]
        tris.append(pts)
    write_stl_ascii(os.path.join(d, "cracked.stl"), "cracked_cube", tris)


def make_points(out):
    d = os.path.join(out, "points")
    os.makedirs(d, exist_ok=True)
    lattice = [(x, y, z) for z in range(5) for y in range(5) for x in range(5)]
    write_obj(os.path.join(d, "lattice.obj"), "5 x 5 x 5 grid of points, spacing 1",
              lattice, comments=["convex hull: the cube [0, 4]^3, volume 64, 8 corner vertices"])

    # Points on the plane z = 2 only.
    flat = []
    for i in range(40):
        a = 2.0 * math.pi * i / 40
        r = 5.0 if i % 2 == 0 else 3.0
        flat.append((r * math.cos(a), r * math.sin(a), 2.0))
    flat.append((0.0, 0.0, 2.0))
    write_obj(os.path.join(d, "flat.obj"), "41 points in the plane z = 2", flat,
              comments=["no volume: every point lies in one plane"])

    line = [(1.0 + 0.5 * i, 2.0 + 1.0 * i, -1.0 + 0.25 * i) for i in range(12)]
    write_obj(os.path.join(d, "collinear.obj"), "12 points on one line", line)

    corners = [(10.0 * (i & 1), 10.0 * ((i >> 1) & 1), 10.0 * ((i >> 2) & 1)) for i in range(8)]
    dupes = []
    for k in range(3):
        dupes += corners
    dupes += [(5.0, 5.0, 5.0), (2.5, 7.5, 1.0), (10.0, 5.0, 5.0), (5.0, 0.0, 10.0), (0.0, 0.0, 5.0)]
    write_obj(os.path.join(d, "duplicates.obj"), "10 mm cube corners, each three times, plus points on and in it",
              dupes, comments=["convex hull: the cube [0, 10]^3, volume 1000"])

    octa = [(10, 0, 0), (-10, 0, 0), (0, 10, 0), (0, -10, 0), (0, 0, 10), (0, 0, -10)]
    pts = [tuple(float(c) for c in p) for p in octa]
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                for a, b in ((2, 3), (5, 1), (4, 4), (1, 8)):
                    c = 10 - a - b
                    pts.append((float(sx * a), float(sy * b), float(sz * c)))
    for s1 in (1, -1):
        for s2 in (1, -1):
            pts += [(5.0 * s1, 5.0 * s2, 0.0), (5.0 * s1, 0.0, 5.0 * s2), (0.0, 5.0 * s1, 5.0 * s2)]
    write_obj(os.path.join(d, "octahedron_faces.obj"),
              "octahedron |x| + |y| + |z| = 10 with extra points on its faces and edges", pts,
              comments=["convex hull: the octahedron, volume 4000 / 3, 6 vertices"])


def make_profiles(out):
    d = os.path.join(out, "profiles")
    os.makedirs(d, exist_ok=True)
    l_shape = [(0, 0, 0), (40, 0, 0), (40, 4, 0), (4, 4, 0), (4, 25, 0), (0, 25, 0)]
    write_obj(os.path.join(d, "l_bracket.obj"), "L outline in the xy plane, as a closed polyline", l_shape,
              lines=[list(range(6)) + [0]], comments=["area 244 mm^2"])

    n = 32
    outer = [(15 * math.cos(2 * math.pi * k / n), 15 * math.sin(2 * math.pi * k / n), 0.0) for k in range(n)]
    inner = [(6 * math.cos(2 * math.pi * k / n), 6 * math.sin(2 * math.pi * k / n), 0.0) for k in range(n)]
    for pts in (outer, inner):
        for k in (0, n // 4, n // 2, 3 * n // 4):
            x, y, _ = pts[k]
            pts[k] = (round(x), round(y), 0.0)
    write_obj(os.path.join(d, "washer.obj"), "32-sided washer outline: outer radius 15, hole radius 6",
              outer + inner, lines=[list(range(n)) + [0], [n + k for k in reversed(range(n))] + [n + n - 1]],
              comments=["area (32 / 2) (15^2 - 6^2) sin(2 pi / 32), the hole runs clockwise"])

    knob = [(0, 0, 0), (12, 0, 0), (12, 0, 5), (8, 0, 8), (8, 0, 15), (0, 0, 15)]
    write_obj(os.path.join(d, "knob.obj"), "half profile of a knob in the xz plane, axis along z", knob,
              lines=[list(range(6)) + [0]], comments=["revolve about the z axis"])


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                                                             "examples")
    os.makedirs(out, exist_ok=True)
    make_cube(out)
    make_bracket(out)
    make_broken(out)
    make_points(out)
    make_profiles(out)


if __name__ == "__main__":
    main()
