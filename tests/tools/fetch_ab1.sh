#!/bin/sh
# Rebuild the .ab1 fixture corpus from Biopython's test suite.
#
#   tests/tools/fetch_ab1.sh [DIR]      default DIR is tests/fixtures/ab1
#
# Unlike the large-record corpus (tests/tools/fetch_big.sh), these files *are*
# committed: 1.72 MB for all eight, the largest 293 kB, so the suite runs
# offline against real instrument output. This script exists so the corpus can
# be rebuilt or extended, and so its provenance is written down next to it.
#
# Biopython is distributed under the Biopython License Agreement / BSD
# 3-Clause; the files are test data from its Tests/Abi directory.
set -eu

dir="${1:-tests/fixtures/ab1}"
mkdir -p "$dir"
base="https://raw.githubusercontent.com/biopython/biopython/master/Tests/Abi"

# file | what it is here for
get() {
  name="$1"; why="$2"
  if [ -s "$dir/$name" ]; then
    printf '%-24s %9s bytes  (have it)  %s\n' "$name" "$(wc -c <"$dir/$name")" "$why"
    return 0
  fi
  curl -sS --fail --retry 3 --retry-delay 2 "$base/$name" -o "$dir/$name.part"
  mv "$dir/$name.part" "$dir/$name"
  printf '%-24s %9s bytes  %s\n' "$name" "$(wc -c <"$dir/$name")" "$why"
}

get 310.ab1               "ABI PRISM 310, quality stored as zeros throughout"
get 3100.ab1              "ABI 3100"
get 3730.ab1              "ABI 3730; the basecaller called four ambiguity codes in the first 13 bases"
get A6_1-DB3.ab1          "a real sample from a 3730"
get empty.ab1             "a run the basecaller found five N in"
get no_smpl1.ab1          "no sample name, no instrument, no run date; PBAS1 and PBAS2 differ"
get nonascii_encoding.ab1 "a sample comment that is not valid UTF-8"
get fake.ab1              "26 bytes of nothing: must be refused, not half-parsed"
