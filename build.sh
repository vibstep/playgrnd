#!/bin/bash
# build.sh [cargo arguments, default: build --release] : cargo inside the memory guard (tools/memguard.sh), with the
# toolchain of ~/.cargo/bin (CARGO_HOME/bin when CARGO_HOME is set). TARGET=<name> builds into target/<name> (one
# directory per concurrent builder, so that two builds do not wait for each other's lock); JOBS=<n> compiler jobs
# (default 4). The binaries the run scripts take (README.md, "Build"):
#   TARGET=vrs ./build.sh build --release -p srif -p srif-track -p srif-vrs -p srif-eval --features srif/vrs,srif-track/vrs
cd "$(dirname "$0")"
export PATH=${CARGO_HOME:-$HOME/.cargo}/bin:$PATH CARGO_TARGET_DIR=$PWD/target/${TARGET:-main} CARGO_BUILD_JOBS=${JOBS:-4}
if [ $# -eq 0 ]; then set -- build --release; fi
exec $PWD/tools/memguard.sh cargo "$@"
