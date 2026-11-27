#!/bin/sh
# Builds a small electronics tray from primitives: an 80 x 60 x 40 mm box,
# hollowed out from the top with 2 mm walls and floor, a cable hole through
# the front wall and four screw holes through the floor.
#
#   sh examples/enclosure.sh [path/to/solidmesh]
#
# Results go to examples/out/. Every step is checked; the script stops at the
# first failure. The expected volume is worked out at the end.
set -eu

here=$(cd "$(dirname "$0")" && pwd)
sm=${1:-"$here/../build/solidmesh"}
out="$here/out"
mkdir -p "$out"

run() {
    echo "+ solidmesh $*"
    "$sm" "$@"
}

# The outer shell, and the pocket that hollows it. The pocket starts 2 mm
# above the floor and pokes 2 mm out of the top so the tray is open.
run make box --size 80,60,40 -o "$out/shell.obj"
run make box --size 76,56,40 -o "$out/pocket.obj"
run transform "$out/pocket.obj" --translate 0,0,2 -o "$out/pocket.obj"
run boolean difference "$out/shell.obj" "$out/pocket.obj" -o "$out/tray.obj"

# A cable hole: a 32-sided cylinder lying along y, through the front wall.
run make cylinder --radius 4 --height 10 --segments 32 -o "$out/cable.obj"
run transform "$out/cable.obj" --rotate-x 90 --translate 10.5,-29,-5.25 -o "$out/cable.obj"
run boolean difference "$out/tray.obj" "$out/cable.obj" -o "$out/tray.obj"

# Four screw holes, cut in one go by merging four pins into one input.
run make cylinder --radius 1.6 --height 6 --segments 16 -o "$out/pin.obj"
for corner in 30.25,20.25 -30.25,20.25 30.25,-20.25 -30.25,-20.25; do
    x=${corner%,*}
    y=${corner#*,}
    run transform "$out/pin.obj" --translate "$x,$y,-19" -o "$out/pin_$x,$y.obj"
done
run merge "$out"/pin_*.obj -o "$out/pins.obj"
run boolean difference "$out/tray.obj" "$out/pins.obj" -o "$out/tray.obj" --stats

run check "$out/tray.obj"
run mass "$out/tray.obj" --density 0.00124
run convert "$out/tray.obj" -o "$out/tray.stl"

# Expected volume, in mm^3:
#   box minus pocket       80 * 60 * 40 - 76 * 56 * 38       = 30272
#   cable hole             (32 / 2) * 4^2 * sin(2 pi / 32) * 2 wall
#   screw holes            4 * (16 / 2) * 1.6^2 * sin(2 pi / 16) * 2 floor
#   total                  30272 - 512 sin(pi / 16) - 163.84 sin(pi / 8)
#                          = 30109.41490...
echo "expected volume: 30109.4149 mm^3"
