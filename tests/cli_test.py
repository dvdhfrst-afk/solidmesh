#!/usr/bin/env python3
"""Command-line tests for the solidmesh binary.

Runs the command the way a user would, against the samples in examples/
and files made on the fly, and checks exit statuses, printed values and the
files written. Written files are checked with tools/meshstat.py, an
independent reader, rather than with solidmesh itself.

usage: python3 tests/cli_test.py path/to/solidmesh [name-filter...]
"""

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import meshstat  # noqa: E402

EX = os.path.join(ROOT, "examples")
BIN = None
TMP = None
TESTS = []


def test(fn):
    TESTS.append(fn)
    return fn


class Failure(Exception):
    pass


def run(*args, expect=0):
    proc = subprocess.run([BIN] + [str(a) for a in args], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          universal_newlines=True)
    if expect is not None and proc.returncode != expect:
        raise Failure("solidmesh %s: exit %d, expected %d\nstdout: %s\nstderr: %s" %
                      (" ".join(str(a) for a in args), proc.returncode, expect, proc.stdout, proc.stderr))
    return proc


def run_json(*args, expect=0):
    return json.loads(run(*args, expect=expect).stdout)


def tmp(name):
    return os.path.join(TMP, name)


def ex(*parts):
    return os.path.join(EX, *parts)


def check(cond, what):
    if not cond:
        raise Failure(what)


def near(a, b, tol, what):
    if not abs(a - b) <= tol:
        raise Failure("%s: %r vs %r (tolerance %g)" % (what, a, b, tol))


def field(text, label):
    """Value printed after 'label:' in human-readable output."""
    for line in text.splitlines():
        if line.startswith(label + ":"):
            return line.split(":", 1)[1].strip()
    raise Failure("no '%s:' line in output:\n%s" % (label, text))


# --- general ---------------------------------------------------------------

@test
def version_and_help():
    out = run("--version").stdout
    check(out.startswith("solidmesh ") and out.count(".") == 2, "version line: " + out)
    usage = run("help").stdout
    for name in ("info", "check", "convert", "make", "transform", "boolean", "mass", "compare", "merge"):
        check("  " + name + " " in usage, "help lists " + name)
        text = run("help", name).stdout
        check(text.startswith("usage: solidmesh " + name), "help " + name)
        check(run(name, "--help").stdout == text, name + " --help matches help " + name)


@test
def usage_errors_exit_2():
    check("usage:" in run(expect=2).stderr, "no arguments prints usage")
    check("no command named 'frobnicate'" in run("frobnicate", expect=2).stderr, "unknown command")
    err = run("info", ex("cube.obj"), "--bogus", expect=2).stderr
    check("unknown option --bogus" in err and "solidmesh help info" in err, err)
    run("make", "box", expect=2)  # no output file
    run("make", "pyramid", "-o", tmp("x.obj"), expect=2)
    run("make", "box", "--radius", "2", "-o", tmp("x.obj"), expect=2)
    run("make", "box", "--size", "1,2", "-o", tmp("x.obj"), expect=2)
    run("make", "sphere", "--segments", "2", "-o", tmp("x.obj"), expect=2)
    run("make", "torus", "--major-radius", "1", "--minor-radius", "2", "-o", tmp("x.obj"), expect=2)
    run("transform", ex("cube.obj"), "--scale", "0", "-o", tmp("x.obj"), expect=2)
    run("transform", ex("cube.obj"), "--mirror", "w", "-o", tmp("x.obj"), expect=2)
    run("compare", ex("cube.obj"), expect=2)
    run("convert", ex("cube.obj"), "-o", tmp("x.step"), expect=2)
    run("info", ex("cube.obj"), "--json=yes", expect=2)


@test
def file_errors_exit_3():
    err = run("info", tmp("missing.obj"), expect=3).stderr
    check("cannot open" in err, err)
    bad = tmp("bad.obj")
    with open(bad, "w") as f:
        f.write("v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 7\n")
    err = run("check", bad, expect=3).stderr
    check(bad + ":4:" in err and "has 3 vertices" in err, err)
    run("convert", ex("cube.obj"), "-o", os.path.join(TMP, "no", "such", "dir.obj"), expect=3)


# --- info and check ----------------------------------------------------------

@test
def info_bracket():
    out = run("info", ex("bracket.obj")).stdout
    check(field(out, "volume") == "7320", out)
    check(field(out, "area") == "4388", out)
    check(field(out, "size") == "40 x 30 x 25", out)
    check(field(out, "genus") == "0" and field(out, "closed") == "yes", out)
    check(field(out, "polygons").startswith("8 split"), out)
    j = run_json("info", "--json", ex("bracket.obj"))
    check(j["volume"] == 7320 and j["area"] == 4388 and j["euler"] == 2, j)
    # Centroid of the L: x = (160 * 20 + 84 * 2) / 244, z = (160 * 2 + 84 * 14.5) / 244.
    near(j["centroid"][0], (160 * 20 + 84 * 2) / 244.0, 1e-12, "centroid x")
    near(j["centroid"][2], (160 * 2 + 84 * 14.5) / 244.0, 1e-12, "centroid z")


@test
def info_samples_match_independent_reader():
    for name in ("cube.obj", "bracket.obj", "sphere.stl", "torus.obj", "peg.stl"):
        j = run_json("info", "--json", ex(name))
        s = meshstat.mesh_stats(ex(name))
        check(j["vertices"] == s["vertices"] and j["faces"] == s["faces"], name + " counts")
        check(j["edges"] == s["edges"] and j["euler"] == s["euler"], name + " topology")
        near(j["volume"], s["volume"], 1e-9 * abs(s["volume"]), name + " volume")
        near(j["area"], s["area"], 1e-9 * s["area"], name + " area")
        check(j["closed"] and s["closed"], name + " closed")
    check(run_json("info", "--json", ex("torus.obj"))["genus"] == 1, "torus genus")


@test
def info_sphere_stl_is_welded():
    j = run_json("info", "--json", ex("sphere.stl"))
    check(j["format"] == "STL (binary)", j["format"])
    check(j["vertices"] == 48 * 23 + 2, "sphere vertices %d" % j["vertices"])
    check(j["weld"]["vertices_merged"] == 3 * j["faces"] - j["vertices"], "weld count")
    out = run("info", "--no-weld", ex("sphere.stl")).stdout
    check(field(out, "vertices") == str(3 * j["faces"]), out)
    check(field(out, "closed").startswith("no"), out)


@test
def info_point_set():
    out = run("info", ex("points", "lattice.obj")).stdout
    check(field(out, "vertices") == "125" and field(out, "faces") == "0", out)
    check(field(out, "size") == "4 x 4 x 4", out)


@test
def info_warns_about_ignored_elements():
    proc = run("info", ex("profiles", "l_bracket.obj"))
    check("line and point elements are ignored" in proc.stderr, proc.stderr)
    check(run("info", "-q", ex("profiles", "l_bracket.obj")).stderr == "", "quiet")


@test
def check_good_samples():
    for name in ("cube.obj", "bracket.obj", "sphere.stl", "torus.obj", "peg.stl"):
        out = run("check", ex(name)).stdout
        check("ok: closed, manifold" in out, out)


@test
def check_broken_samples():
    expected = {
        "open_box.obj": {"boundary_edge": 4},
        "flipped_faces.obj": {"inconsistently_oriented_edge": 4},
        "inside_out.obj": {"inside_out_shell": 1},
        "duplicate_face.obj": {"duplicate_face": 1, "non_manifold_edge": 3},
        "t_junction.obj": {"boundary_edge": 3},
        "split_vertices.obj": {"boundary_edge": 24, "duplicate_vertex": 16},
        "bowtie.obj": {"non_manifold_vertex": 1},
        "fin.obj": {"non_manifold_edge": 1, "boundary_edge": 2},
        "overlap.obj": {"self_intersecting_face_pair": 12},
        "sphere_holes.obj": {"boundary_edge": 18},
    }
    for name, counts in expected.items():
        j = run_json("check", "--json", ex("broken", name), expect=1)
        check(not j["solid"], name + " flagged")
        for key, n in counts.items():
            check(j["counts"][key] == n, "%s: %s = %d, expected %d" % (name, key, j["counts"][key], n))
    out = run("check", ex("broken", "open_box.obj"), expect=1).stdout
    check("4 boundary edges" in out and "not a valid solid" in out, out)


@test
def check_cracked_stl_needs_tolerance():
    j = run_json("check", "--json", ex("broken", "cracked.stl"), expect=1)
    check(j["counts"]["boundary_edge"] > 0, "cracks found")
    out = run("check", "--weld-tol", "0.001", ex("broken", "cracked.stl")).stdout
    check("volume 8000," in out, out)


@test
def check_skip_self_intersections():
    out = run("check", "--no-self-intersections", ex("broken", "overlap.obj")).stdout
    check("self-intersections not checked" in out, out)


# --- make, convert, merge ------------------------------------------------------

@test
def make_shapes_known_volumes():
    cases = [
        (["box", "--size", "2,3,4"], 24.0),
        (["cube", "--size", "3", "--divisions", "4"], 27.0),
        (["cylinder", "--radius", "2", "--height", "5", "--segments", "6"], 0.5 * 6 * 4 * math.sin(math.pi / 3) * 5),
        (["torus", "--major-radius", "3", "--minor-radius", "1", "--segments", "8", "--minor-segments", "4"],
         8 * math.sin(2 * math.pi / 8) * 3 * 0.5 * 4 * 1 * math.sin(2 * math.pi / 4)),
        (["icosphere", "--radius", "1", "--subdivisions", "0"],
         5.0 / 12.0 * (3 + math.sqrt(5)) * (1 / math.sin(2 * math.pi / 5)) ** 3),
    ]
    for i, (args, volume) in enumerate(cases):
        path = tmp("shape%d.off" % i)
        run("make", *args, "-o", path, "-q")
        s = meshstat.mesh_stats(path)
        check(s["closed"] and s["misoriented_edges"] == 0, args[0] + " closed")
        near(s["volume"], volume, 1e-12 * volume, args[0] + " volume")


@test
def make_sphere_counts():
    path = tmp("ball.obj")
    err = run("make", "sphere", "--radius", "2", "--segments", "12", "--rings", "6", "-o", path).stderr
    check("62 vertices, 120 faces" in err, err)
    s = meshstat.mesh_stats(path)
    near(s["max"][2], 2.0, 0, "north pole")
    near(s["min"][2], -2.0, 0, "south pole")


@test
def convert_round_trips():
    src = ex("torus.obj")
    base = meshstat.mesh_stats(src)
    for fmt, ext, tol in (("obj", ".obj", 0), ("off", ".off", 0), ("stl-ascii", ".stl", 0),
                          ("stl", ".stl", 1e-5)):
        a = tmp("rt_a" + ext)
        b = tmp("rt_b.obj")
        run("convert", src, "--format", fmt, "-o", a, "-q")
        run("convert", a, "-o", b, "-q")
        s = meshstat.mesh_stats(b)
        check(s["vertices"] == base["vertices"] and s["faces"] == base["faces"], fmt + " counts")
        near(s["volume"], base["volume"], tol * base["volume"], fmt + " volume")
        if tol == 0:
            with open(src) as f1, open(b) as f2:
                v1 = [l for l in f1 if l.startswith("v ")]
                v2 = [l for l in f2 if l.startswith("v ")]
            # STL stores triangles, not a vertex list, so the order can change.
            check(sorted(v1) == sorted(v2), fmt + " coordinates survive exactly")


@test
def convert_ascii_stl_name_and_binary_header():
    a = tmp("named.stl")
    run("convert", ex("cube.obj"), "--format", "stl-ascii", "--name", "lid", "-o", a, "-q")
    with open(a) as f:
        check(f.readline().strip() == "solid lid", "solid name")
    b = tmp("binary.stl")
    run("convert", ex("cube.obj"), "-o", b, "-q")
    with open(b, "rb") as f:
        data = f.read()
    check(len(data) == 84 + 50 * 12 and not data.startswith(b"solid"), "binary layout")


@test
def convert_weld_options():
    out = tmp("peg_split.obj")
    run("convert", "--no-weld", ex("peg.stl"), "-o", out, "-q")
    s = meshstat.mesh_stats(out)
    check(s["vertices"] == 3 * 96 and s["boundary_edges"] == 3 * 96, "unwelded corners")
    fixed = tmp("split_fixed.obj")
    run("convert", "--weld-tol", "1e-9", "--compact", ex("broken", "split_vertices.obj"), "-o", fixed, "-q")
    s = meshstat.mesh_stats(fixed)
    check(s["vertices"] == 8 and s["closed"], "welded split vertices")
    near(s["volume"], 8000.0, 1e-9, "welded volume")


@test
def merge_keeps_shells():
    a, b, m = tmp("m_a.obj"), tmp("m_b.obj"), tmp("merged.obj")
    run("make", "box", "--size", "1", "-o", a, "-q")
    run("make", "sphere", "--radius", "0.5", "-o", b, "-q")
    run("transform", b, "--translate", "3,0,0", "-o", b, "-q")
    run("merge", a, b, "-o", m, "-q")
    j = run_json("check", "--json", m)
    check(j["shells"] == 2 and j["solid"], "two separate solids")
    near(j["volume"], 1.0 + meshstat.mesh_stats(b)["volume"], 1e-12, "merged volume")


# --- transform -----------------------------------------------------------------

@test
def transform_steps_in_order():
    src = tmp("t_src.obj")
    run("make", "box", "--size", "2,4,6", "-o", src, "-q")
    a, b = tmp("t_a.obj"), tmp("t_b.obj")
    run("transform", src, "--rotate-z", "90", "--translate", "10,0,0", "-o", a, "-q")
    run("transform", src, "--translate", "10,0,0", "--rotate-z", "90", "-o", b, "-q")
    sa, sb = meshstat.mesh_stats(a), meshstat.mesh_stats(b)
    check(sa["min"] == [8.0, -1.0, -3.0] and sa["max"] == [12.0, 1.0, 3.0], "rotate then move: %r" % sa)
    check(sb["min"] == [-2.0, 9.0, -3.0] and sb["max"] == [2.0, 11.0, 3.0], "move then rotate: %r" % sb)


@test
def transform_mirror_and_negative_scale_stay_outward():
    for step in (["--mirror", "x"], ["--scale", "-1,2,1"], ["--scale", "-1"]):
        out = tmp("mirrored.obj")
        run("transform", ex("bracket.obj"), *step, "-o", out, "-q")
        s = meshstat.mesh_stats(out)
        factor = 2.0 if step[1] == "-1,2,1" else 1.0
        near(s["volume"], 7320.0 * factor, 1e-9, " ".join(step))
        check(s["misoriented_edges"] == 0, "orientation after " + " ".join(step))
        run("check", out, "-q")


@test
def transform_center_and_drop():
    out = tmp("placed.obj")
    run("transform", ex("bracket.obj"), "--center", "--drop", "-o", out, "-q")
    s = meshstat.mesh_stats(out)
    check(s["min"] == [-20.0, -15.0, 0.0] and s["max"] == [20.0, 15.0, 25.0], "placed: %r" % s)
    run("transform", ex("cube.obj"), "--rotate", "1,1,1,120", "-o", out, "-q")
    s = meshstat.mesh_stats(out)
    near(s["volume"], 1000.0, 1e-9, "rotated cube volume")
    # A third of a turn about the diagonal maps the cube onto itself.
    for k in range(3):
        near(s["min"][k], 0.0, 1e-12, "rotated min")
        near(s["max"][k], 10.0, 1e-12, "rotated max")


# --- boolean ---------------------------------------------------------------------

def overlapping_boxes():
    a, b = tmp("box_a.obj"), tmp("box_b.obj")
    run("make", "box", "--size", "2", "-o", a, "-q")
    run("make", "box", "--size", "2", "-o", b, "-q")
    run("transform", b, "--translate", "1,0.5,0.25", "-o", b, "-q")
    return a, b


@test
def boolean_boxes_exact():
    a, b = overlapping_boxes()
    for op, volume in (("union", 13.375), ("intersection", 2.625), ("difference", 5.375), ("subtract", 5.375),
                       ("intersect", 2.625)):
        out = tmp("bool_%s.obj" % op)
        j = run_json("boolean", op, a, b, "-o", out, "--json")
        check(j["volume"] == volume, "%s volume %r" % (op, j["volume"]))
        check(j["intersection_curves"] == 1 and j["shells"] == 1 and j["genus"] == 0, op + " topology")
        s = meshstat.mesh_stats(out)
        check(s["closed"] and s["misoriented_edges"] == 0 and s["euler"] == 2, op + " output closed")
        near(s["volume"], volume, 1e-12, op + " written volume")
    near(meshstat.mesh_stats(tmp("bool_intersection.obj"))["area"], 11.75, 1e-12, "intersection area")


@test
def boolean_stats_output():
    a, b = overlapping_boxes()
    out = run("boolean", "union", a, b, "-o", tmp("u.obj"), "--stats").stdout
    check(field(out, "volume") == "13.375", out)
    check(field(out, "curves").startswith("1 "), out)


@test
def boolean_refuses_touching_boxes():
    a, b = tmp("touch_a.obj"), tmp("touch_b.obj")
    run("make", "box", "--size", "20", "-o", a, "-q")
    run("make", "box", "--size", "20", "-o", b, "-q")
    run("transform", b, "--translate", "20,0,0", "-o", b, "-q")
    proc = run("boolean", "union", a, b, "-o", tmp("never.obj"), expect=5)
    check("general position" in proc.stderr and "near (" in proc.stderr, proc.stderr)
    check(not os.path.exists(tmp("never.obj")), "no output written")
    # The same pair nudged off the shared plane works.
    run("transform", a, "--translate", "0.1,0.3,0.2", "-o", a, "-q")
    j = run_json("boolean", "union", a, b, "-o", tmp("nudged.obj"), "--json")
    near(j["volume"], 16000.0 - 0.1 * 19.7 * 19.8, 1e-9, "nudged union")


@test
def boolean_refuses_invalid_inputs():
    a, _ = overlapping_boxes()
    proc = run("boolean", "union", ex("broken", "open_box.obj"), a, "-o", tmp("x.obj"), expect=4)
    check("open_box.obj" in proc.stderr and "boundary edges" in proc.stderr, proc.stderr)
    run("boolean", "xor", a, a, "-o", tmp("x.obj"), expect=2)
    run("boolean", "union", a, "-o", tmp("x.obj"), expect=2)
    run("boolean", "union", a, tmp("nope.obj"), "-o", tmp("x.obj"), expect=3)


@test
def boolean_curved_inclusion_exclusion():
    a, b = tmp("s1.obj"), tmp("s2.stl")
    run("make", "sphere", "--radius", "1", "--segments", "24", "--rings", "12", "-o", a, "-q")
    run("make", "icosphere", "--radius", "0.8", "--subdivisions", "2", "-o", b, "-q")
    run("transform", b, "--rotate", "1,2,3,17", "--translate", "0.9,0.13,0.07", "-o", b, "-q")
    va = run_json("info", "--json", a)["volume"]
    vb = run_json("info", "--json", b)["volume"]
    v = {}
    for op in ("union", "intersection", "difference"):
        v[op] = run_json("boolean", op, a, b, "-o", tmp("c_%s.obj" % op), "--json")["volume"]
    near(v["union"] + v["intersection"], va + vb, 1e-12 * (va + vb), "union + intersection")
    near(v["difference"] + v["intersection"], va, 1e-12 * va, "difference + intersection")


@test
def enclosure_walkthrough():
    work = tmp("walk")
    shutil.copytree(EX, work)
    proc = subprocess.run(["sh", os.path.join(work, "enclosure.sh"), BIN], stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True)
    check(proc.returncode == 0, "enclosure.sh failed:\n" + proc.stdout + proc.stderr)
    tray = os.path.join(work, "out", "tray.obj")
    s = meshstat.mesh_stats(tray)
    expected = 30272 - 512 * math.sin(math.pi / 16) - 163.84 * math.sin(math.pi / 8)
    near(s["volume"], expected, 1e-8, "tray volume")
    check(s["closed"] and s["euler"] == 2 - 2 * 5, "tray has genus 5")
    stl = meshstat.mesh_stats(os.path.join(work, "out", "tray.stl"))
    near(stl["volume"], expected, 1e-3, "tray.stl volume")


# --- mass and compare ------------------------------------------------------------------

@test
def mass_bracket():
    j = run_json("mass", "--json", "--density", "0.00124", ex("bracket.obj"))
    near(j["mass"], 7320 * 0.00124, 1e-12, "mass")
    out = run("mass", ex("cube.obj")).stdout
    check(field(out, "centroid") == "5 5 5", out)
    # A 10 mm cube about its centroid: I = m (a^2 + a^2) / 12 = 1000 * 200 / 12.
    j = run_json("mass", "--json", ex("cube.obj"))
    near(j["inertia"][0][0], 1000 * 200 / 12.0, 1e-9, "cube inertia")
    near(j["principal_moments"][2], 1000 * 200 / 12.0, 1e-9, "cube principal")
    j = run_json("mass", "--json", "--about-origin", ex("cube.obj"))
    near(j["inertia"][0][0], 1000 * 200 / 12.0 + 1000 * 50, 1e-9, "parallel axis")
    run("mass", ex("broken", "open_box.obj"), expect=4)


@test
def compare_known_distances():
    a, b = tmp("cmp_a.obj"), tmp("cmp_b.obj")
    run("make", "box", "--size", "2", "--divisions", "2", "-o", a, "-q")
    run("make", "box", "--size", "2.2", "--divisions", "2", "-o", b, "-q")
    j = run_json("compare", "--json", a, b, "--samples", "3000")
    near(j["a_to_b"]["max"], 0.1, 1e-12, "small to big")
    near(j["b_to_a"]["max"], 0.1 * math.sqrt(3), 1e-12, "big to small")
    near(j["hausdorff"], 0.1 * math.sqrt(3), 1e-12, "hausdorff")
    near(j["relative_volume_change"], 2.2 ** 3 / 8 - 1, 1e-12, "volume change")
    run("compare", a, b, "--max-distance", "0.2")
    out = run("compare", a, b, "--max-distance", "0.15", expect=1).stdout
    check("distance limit exceeded" in out, out)
    run("compare", a, b, "--max-volume-change", "0.35")
    run("compare", a, b, "--max-volume-change", "0.3", expect=1)
    run("compare", a, b, "--max-volume-change", "0.35", "--max-distance", "0.01", expect=1)


@test
def compare_is_deterministic():
    one = run("compare", ex("sphere.stl"), ex("torus.obj"), "--samples", "2000", "--seed", "7").stdout
    two = run("compare", ex("sphere.stl"), ex("torus.obj"), "--samples", "2000", "--seed", "7").stdout
    other = run("compare", ex("sphere.stl"), ex("torus.obj"), "--samples", "2000", "--seed", "8").stdout
    check(one == two, "same seed, same output")
    check(field(one, "A to B") != field(other, "A to B"), "seed changes the samples")
    j = run_json("compare", "--json", ex("sphere.stl"), ex("sphere.stl"), "--samples", "500")
    near(j["hausdorff"], 0.0, 1e-12, "self distance")


def main():
    global BIN, TMP
    if len(sys.argv) < 2:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    BIN = os.path.abspath(sys.argv[1])
    filters = sys.argv[2:]
    TMP = tempfile.mkdtemp(prefix="solidmesh-cli-")
    passed = failed = 0
    try:
        for fn in TESTS:
            if filters and not any(f in fn.__name__ for f in filters):
                continue
            try:
                fn()
                passed += 1
            except Failure as e:
                failed += 1
                print("FAIL %s\n    %s" % (fn.__name__, str(e).replace("\n", "\n    ")))
            except Exception as e:  # a crash in the test itself
                failed += 1
                print("FAIL %s\n    %s: %s" % (fn.__name__, type(e).__name__, e))
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("cli tests: %d passed, %d failed" % (passed, failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
