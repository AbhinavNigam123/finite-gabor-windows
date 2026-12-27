#!/usr/bin/env bash
# Run from a copy of this directory with Lean 4.24.0 and Mathlib v4.24.0 on LEAN_PATH.
set -eu
export LEAN_PATH="${LEAN_PATH}:$PWD"
for name in Base Bounds Cells Trig GroundState Minimal Fourier Split Transform Coordinates Completeness Descent Counterexample Local
do
  echo "Checking ${name}"
  lean -j4 -o "${name}.olean" "${name}.lean"
done
