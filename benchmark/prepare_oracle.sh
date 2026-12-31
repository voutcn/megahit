#!/usr/bin/env bash
set -euo pipefail

ROOT=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
ORACLE_URL=${MEGAHIT_ORACLE_URL:-https://github.com/voutcn/megahit.git}
ORACLE_COMMIT=${MEGAHIT_ORACLE_COMMIT:-e2342251cadbe1f4a20b671a9794a6ec09931e4e}
SOURCE_DIR=${MEGAHIT_ORACLE_SOURCE_DIR:-$ROOT/benchmark/tools/megahit-cpp}
BUILD_DIR=${MEGAHIT_ORACLE_BUILD_DIR:-$ROOT/release}
PATCH=${MEGAHIT_ORACLE_PATCH:-$ROOT/benchmark/oracle.patch}
SOURCE_ONLY=false
if [[ ${1:-} == "--source-only" ]]; then
    SOURCE_ONLY=true
elif [[ $# -gt 0 ]]; then
    echo "usage: bash benchmark/prepare_oracle.sh [--source-only]" >&2
    exit 2
fi

fail() {
    echo "prepare_oracle: $*" >&2
    exit 1
}

command -v git >/dev/null || fail "git is required"
command -v python3 >/dev/null || fail "python3 is required"
[[ -f $PATCH ]] || fail "missing oracle patch: $PATCH"

if [[ -e $BUILD_DIR/.oracle-source.json ]]; then
    recorded_commit=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["oracle_commit"])' "$BUILD_DIR/.oracle-source.json")
    recorded_patch=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["patch_sha256"])' "$BUILD_DIR/.oracle-source.json")
    current_patch=$(python3 -c 'import hashlib,sys; print(hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest())' "$PATCH")
    [[ $recorded_commit == "$ORACLE_COMMIT" && $recorded_patch == "$current_patch" ]] || \
        fail "refusing to overwrite a build prepared with different source or patch: $BUILD_DIR"
elif [[ -e $BUILD_DIR ]] && [[ -n $(ls -A "$BUILD_DIR" 2>/dev/null) ]]; then
    fail "refusing to overwrite nonempty build directory without oracle provenance: $BUILD_DIR"
fi

if [[ -d $SOURCE_DIR/.git ]]; then
    if ! actual_commit=$(git -C "$SOURCE_DIR" rev-parse --verify HEAD 2>/dev/null); then
        if ! actual_url=$(git -C "$SOURCE_DIR" remote get-url origin 2>/dev/null); then
            git -C "$SOURCE_DIR" remote add origin "$ORACLE_URL"
            actual_url=$ORACLE_URL
        fi
        [[ $actual_url == "$ORACLE_URL" ]] || \
            fail "origin URL differs from $ORACLE_URL; refusing to overwrite it"
        git -C "$SOURCE_DIR" fetch --depth 1 origin "$ORACLE_COMMIT"
        git -C "$SOURCE_DIR" checkout --detach FETCH_HEAD
    else
        [[ $actual_commit == "$ORACLE_COMMIT" ]] || \
            fail "source revision is $actual_commit, expected $ORACLE_COMMIT; refusing to overwrite it"
    fi
else
    if [[ -e $SOURCE_DIR ]] && [[ -n $(ls -A "$SOURCE_DIR" 2>/dev/null) ]]; then
        fail "source directory is nonempty and is not a Git checkout: $SOURCE_DIR"
    fi
    mkdir -p "$SOURCE_DIR"
    git -C "$SOURCE_DIR" init -q
    git -C "$SOURCE_DIR" remote add origin "$ORACLE_URL"
    git -C "$SOURCE_DIR" fetch --depth 1 origin "$ORACLE_COMMIT"
    git -C "$SOURCE_DIR" checkout --detach FETCH_HEAD
fi
actual_url=$(git -C "$SOURCE_DIR" remote get-url origin)
[[ $actual_url == "$ORACLE_URL" ]] || \
    fail "origin URL $actual_url differs from $ORACLE_URL; refusing to overwrite it"
untracked=$(git -C "$SOURCE_DIR" ls-files --others -z)
[[ -z $untracked ]] || fail "untracked files in oracle checkout: $untracked"

if ! cmp -s <(git -C "$SOURCE_DIR" diff --binary HEAD) "$PATCH"; then
    git -C "$SOURCE_DIR" diff --quiet HEAD || fail "unexpected source changes in $SOURCE_DIR"
    git -C "$SOURCE_DIR" apply --check "$PATCH"
    git -C "$SOURCE_DIR" apply "$PATCH"
fi
cmp -s <(git -C "$SOURCE_DIR" diff --binary HEAD) "$PATCH" || \
    fail "effective oracle patch does not match $PATCH"

mkdir -p "$BUILD_DIR"
ORACLE_URL="$actual_url" ORACLE_COMMIT="$ORACLE_COMMIT" ORACLE_PATCH="$PATCH" \
ORACLE_SOURCE_DIR="$SOURCE_DIR" python3 - "$BUILD_DIR/.oracle-source.json" <<'PY'
import hashlib
import json
import os
import subprocess
import sys

record = {
    "oracle_url": os.environ["ORACLE_URL"],
    "oracle_commit": os.environ["ORACLE_COMMIT"],
    "oracle_source_dir": os.environ["ORACLE_SOURCE_DIR"],
    "patch_path": os.environ["ORACLE_PATCH"],
    "patch_sha256": hashlib.sha256(open(os.environ["ORACLE_PATCH"], "rb").read()).hexdigest(),
    "effective_diff_sha256": hashlib.sha256(subprocess.check_output([
        "git", "-C", os.environ["ORACLE_SOURCE_DIR"], "diff", "--binary", "HEAD",
    ])).hexdigest(),
}
with open(sys.argv[1], "w") as handle:
    json.dump(record, handle, indent=2, sort_keys=True)
    handle.write("\n")
PY

if [[ $SOURCE_ONLY == true ]]; then
    printf '%s\n' "$SOURCE_DIR"
    exit 0
fi

command -v cmake >/dev/null || fail "cmake is required"
configure=(
    cmake -S "$SOURCE_DIR" -B "$BUILD_DIR"
    -DCMAKE_BUILD_TYPE=Release
    '-DCMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG'
)
if [[ $(uname -s) == Darwin && $(uname -m) == arm64 ]]; then
    prefix=${HOMEBREW_PREFIX:-/opt/homebrew}
    [[ -x $prefix/opt/llvm/bin/clang && -x $prefix/opt/llvm/bin/clang++ ]] || \
        fail "Homebrew LLVM is required; run brew install llvm libomp or set HOMEBREW_PREFIX"
    [[ -f $prefix/opt/libomp/lib/libomp.dylib && -d $prefix/opt/libomp/include ]] || \
        fail "Homebrew libomp is required; run brew install llvm libomp or set HOMEBREW_PREFIX"
    configure+=(
        "-DCMAKE_C_COMPILER=$prefix/opt/llvm/bin/clang"
        "-DCMAKE_CXX_COMPILER=$prefix/opt/llvm/bin/clang++"
        "-DCMAKE_CXX_FLAGS=-I$prefix/opt/libomp/include -mcpu=apple-m3"
        "-DCMAKE_EXE_LINKER_FLAGS=-L$prefix/opt/libomp/lib -Wl,-rpath,$prefix/opt/libomp/lib"
        "-DOpenMP_CXX_FLAGS=-Xpreprocessor -fopenmp"
        "-DOpenMP_CXX_LIB_NAMES=omp"
        "-DOpenMP_omp_LIBRARY=$prefix/opt/libomp/lib/libomp.dylib"
    )
else
    configure+=("-DCMAKE_CXX_FLAGS=-march=native")
fi
"${configure[@]}"
cmake --build "$BUILD_DIR" --parallel "$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)"
mkdir -p "$ROOT/build/logs"
cmake --build "$BUILD_DIR" --target simple_test --parallel 1 > "$ROOT/build/logs/release-simple-test.log" 2>&1
printf '%s\n' "$BUILD_DIR"
