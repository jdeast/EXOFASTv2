#!/bin/sh
# Check the md5 of a model-grid tarball downloaded from Zenodo by hand
# against the pin in exofast_fetchdata.pro (IDL has no built-in md5).
# Usage: install/check_zenodo_md5.sh EXOFASTv2_MIST_v1.2_tracks.tar.gz
dir=$(cd "$(dirname "$0")/.." && pwd)
for f in "$@"; do
  want=$(grep -A3 "file = '$(basename "$f")'" "$dir/exofast_fetchdata.pro" | sed -n "s/.*md5 = '\([0-9a-f]*\)'.*/\1/p")
  [ -z "$want" ] && { echo "$f: no pin in exofast_fetchdata.pro"; continue; }
  got=$( (md5sum "$f" 2>/dev/null || md5 -r "$f") | cut -c1-32)
  [ "$got" = "$want" ] && echo "$f: OK" || echo "$f: MISMATCH (got $got, want $want)"
done
