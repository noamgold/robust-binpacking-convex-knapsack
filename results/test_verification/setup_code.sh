#!/bin/bash
# Recreate the four code versions compared in this study under code/ (regenerated, not committed).
set -e
cd "$(dirname "$0")"
REPO=$(git rev-parse --show-toplevel)
rm -rf code
mkdir -p code/TEST code/main code/v9430211 code/TEST_fix
git -C "$REPO" archive a49bb8d src data | tar -x -C code/TEST        # TEST as checked
git -C "$REPO" archive 1ce47cd src data | tar -x -C code/main        # main
git -C "$REPO" archive 9430211 src | tar -x -C code/v9430211         # October 2025 version
cp -r code/TEST/src code/TEST_fix/src                                # TEST + two-line Omega-DP fix
patch -s -d code/TEST_fix -p1 < omega_dp_fix.patch
ln -s ../TEST/data code/v9430211/data
ln -s ../TEST/data code/TEST_fix/data
echo "code versions ready in $(pwd)/code"
