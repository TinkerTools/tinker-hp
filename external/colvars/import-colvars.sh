#!/usr/bin/env bash
#
#     Sorbonne University
#     Washington University in Saint Louis
#     University of Texas at Austin
#
#     Import the Colvars library from a clone of its upstream repository
#     (https://github.com/Colvars/colvars) into this directory:
#
#       ./import-colvars.sh <upstream-clone> [<commit>]
#
#     <commit> defaults to HEAD of the clone, which is read with git archive
#     and left untouched. The script replaces src/ with the *.h and *.cpp of
#     upstream src/ and the headers of src/cuda/, which the C++ sources include
#     (they are empty without COLVARS_CUDA/COLVARS_HIP; the CUDA kernels *.cu
#     are not copied: Tinker-HP has no GPU build of Colvars), regenerates the
#     source list of Makefile.am and writes VERSION.
#     The Tinker-HP proxy (../source/colvarproxy_tinkerhp*) is not touched:
#     adapt it to the new upstream API by hand, in a separate commit.
#
set -euo pipefail

if [ $# -lt 1 ] || [ $# -gt 2 ]; then
   echo "usage: $0 <upstream-clone> [<commit>]" >&2
   exit 1
fi
upstream=$1
commit=$(git -C "$upstream" rev-parse --verify "${2:-HEAD}^{commit}")
here=$(cd "$(dirname "$0")" && pwd)

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git -C "$upstream" archive "$commit" src | tar -x -C "$tmp"

rm -rf "$here/src"
mkdir "$here/src"
cp "$tmp"/src/*.h "$tmp"/src/*.cpp "$here/src/"
if [ -d "$tmp/src/cuda" ]; then
   mkdir "$here/src/cuda"
   cp "$tmp"/src/cuda/*.h "$here/src/cuda/"
fi

# regenerate the source list between the markers of Makefile.am
begin="# BEGIN sources written by import-colvars.sh"
end="# END sources written by import-colvars.sh"
{
   sed "/^$begin\$/q" "$here/Makefile.am"
   echo "libcolvars_a_SOURCES ="
   for f in $(cd "$here" && ls src/*.cpp | LC_ALL=C sort); do
      echo "libcolvars_a_SOURCES += $f"
   done
   sed -n "/^$end\$/,\$p" "$here/Makefile.am"
} > "$tmp/Makefile.am"
grep -q "^$begin\$" "$tmp/Makefile.am" && grep -q "^$end\$" "$tmp/Makefile.am" || {
   echo "$0: markers not found in Makefile.am" >&2
   exit 1
}
mv "$tmp/Makefile.am" "$here/Makefile.am"

version=$(sed -n 's/^#define COLVARS_VERSION "\(.*\)"/\1/p' "$here/src/colvars_version.h")
cat > "$here/VERSION" <<EOF
COLVARS_VERSION $version
commit $commit
date $(git -C "$upstream" show -s --format=%cs "$commit")
EOF
echo "Colvars $version ($commit) imported, see git status"
