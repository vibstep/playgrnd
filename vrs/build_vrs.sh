#!/bin/bash
# build_vrs.sh : Meta's VRS library (github.com/facebookresearch/vrs), library only (no tools, samples, tests), as
# static position-independent archives for the crate srif-vrs (README.md). No root needed to run it, but it needs
# these Ubuntu packages (installed by root once):
#   pkg-config libboost-dev liblz4-dev libzstd-dev libxxhash-dev libturbojpeg0-dev libjpeg-dev libpng-dev
#   rapidjson-dev libeigen3-dev libfmt-dev cmake ninja-build g++
# (Boost: header-only use, find_package(Boost) without components. Eigen3: for Ocean, below.)
#   VS=<dir>     where everything goes (default $VRS_PREFIX, else ~/vio_ref/vrs_src; build.rs reads the same
#                VRS_PREFIX, so give the same value to the cargo builds when it is not the default):
#                  dl/<name>/<name>.tar.gz   the downloaded source archives (one directory each)
#                  src/<name>/               the unpacked sources (vrs is kept: its headers are the shim's)
#                  lib/libsrif_vrs_deps.a    VRS and Ocean in one archive (what build.rs links)
#                  build/vrs                 build tree (removed at the end unless KEEP=1)
#   JOBS=<n>     compiler jobs (default 2)
# Every compiling step runs through srif/tools/memguard.sh. Re-running skips what is done (stamp files).
# Pinned: VRS at the commit projectaria_tools pins (b38c596, "main Aug 24th, 2026", version.txt 1.4.0). vrs_utils
# (PixelFrame: the image decoding) links Facebook Ocean, which VRS's CMake would `git clone` at configure time (no
# Ubuntu package): the archive of the commit VRS pins (5fca1d27) is given as FETCHCONTENT_SOURCE_DIR_OCEAN and built
# with VRS (OCEAN_BUILD_MINIMAL). rapidjson: VRS's FindRapidjsonLib searches no system path (it would git clone), the
# system's is given as RAPIDJSON_INCLUDE_DIR. No source file of VRS or Ocean is modified.
set -e
VS=${VS:-${VRS_PREFIX:-$HOME/vio_ref/vrs_src}}; J=${JOBS:-2}; KEEP=${KEEP:-0}
HERE=$(cd "$(dirname "$0")" && pwd)
G=$HERE/../tools/memguard.sh
mkdir -p $VS/dl $VS/src $VS/build $VS/lib
GH=https://codeload.github.com
SRCS="
ocean     $GH/facebookresearch/ocean/tar.gz/5fca1d27a9f37e868738b6db09a6b1e00723d80f
vrs       $GH/facebookresearch/vrs/tar.gz/b38c59659f343ff46bcf1283ce0b55929c5cf71c
"
for p in liblz4-dev libzstd-dev libxxhash-dev libturbojpeg0-dev libjpeg-dev libpng-dev rapidjson-dev libeigen3-dev libfmt-dev libboost-dev; do
  dpkg-query -W -f='${Status}' $p 2>/dev/null | grep -q "install ok installed" || { echo "build_vrs: package $p is not installed" >&2; exit 1; }
done
get() {  # get <name>: download (once) and unpack (once) into src/<name>; sha256 checked against build_vrs.sha256
  local n=$1 u; u=$(echo "$SRCS" | awk -v n=$n '$1==n{print $2}')
  mkdir -p $VS/dl/$n
  if [ ! -s $VS/dl/$n/$n.tar.gz ]; then curl -sfL -o $VS/dl/$n/$n.tar.gz.part "$u"; mv $VS/dl/$n/$n.tar.gz.part $VS/dl/$n/$n.tar.gz; fi
  local want have; want=$(awk -v n=$n '$1==n{print $2}' $HERE/build_vrs.sha256 2>/dev/null || true)
  have=$(sha256sum $VS/dl/$n/$n.tar.gz | cut -d' ' -f1)
  # (a mismatch is reported, not fatal: GitHub regenerates its archives now and then; the content is the commit's)
  [ -z "$want" ] || [ "$want" = "$have" ] || echo "build_vrs: WARNING $n: sha256 $have, recorded $want" >&2
  if [ ! -d $VS/src/$n ]; then
    rm -rf $VS/src/$n.part; mkdir -p $VS/src/$n.part
    tar -xzf $VS/dl/$n/$n.tar.gz -C $VS/src/$n.part --strip-components=1; mv $VS/src/$n.part $VS/src/$n
  fi
}
get ocean; get vrs

if [ ! -f $VS/lib/.done_vrs ]; then
  rm -rf $VS/build/vrs
  $G cmake -S $VS/src/vrs -B $VS/build/vrs -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DUNIT_TESTS=OFF -DBUILD_TOOLS=OFF -DBUILD_SAMPLES=OFF -DBUILD_WITH_XPRS=OFF -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
    -DRAPIDJSON_INCLUDE_DIR=/usr/include -DFETCHCONTENT_SOURCE_DIR_OCEAN=$VS/src/ocean -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
    -Wno-dev > $VS/build/vrs.cmake.log 2>&1 || { tail -40 $VS/build/vrs.cmake.log; exit 1; }
  $G cmake --build $VS/build/vrs -j $J --target vrslib vrs_utils > $VS/build/vrs.build.log 2>&1 || { tail -40 $VS/build/vrs.build.log; exit 1; }
  # VRS and Ocean in one archive (the linker rescans an archive until nothing new is resolved, so the cyclic
  # references between the VRS libraries need no link groups)
  rm -f $VS/lib/libsrif_vrs_deps.a
  { echo "CREATE $VS/lib/libsrif_vrs_deps.a"; find $VS/build/vrs -name "*.a" | sort | sed 's/^/ADDLIB /'; echo SAVE; echo END; } | ar -M
  ranlib $VS/lib/libsrif_vrs_deps.a
  find $VS/build/vrs -name "*.a" | sed "s|$VS/build/vrs/||" | sort > $VS/lib/archives.txt
  cp $VS/build/vrs.cmake.log $VS/lib/
  touch $VS/lib/.done_vrs
  echo "build_vrs: $VS/lib/libsrif_vrs_deps.a ($(du -h $VS/lib/libsrif_vrs_deps.a | cut -f1)) from $(wc -l < $VS/lib/archives.txt) archives"
fi
[ "$KEEP" = 1 ] || rm -rf $VS/build
echo "build_vrs: done; $VS ($(du -sh $VS | cut -f1))"
