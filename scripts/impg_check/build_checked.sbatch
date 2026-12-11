#!/bin/bash
#SBATCH -p tux -w tux09 -c 16 --mem 32G -t 3:00:00
# Build impg f773342 with impg_f773342_cigar_check.patch (only addition: the IMPG_CIGAR_CHECK block in get_cigar_ops).
# Toolchain: tux09 (Debian 12, glibc 2.36, system gcc/c++) plus guix cmake 3.25.1. The octopus nodes (Debian 10, glibc 2.28)
# have no c++ and no cmake, and a guix-linked build fails (rustc cannot load proc-macros linked to guix glibc).
# The binary needs glibc 2.36, so it runs on the tux nodes only.
# Source ~/git/impg_checked (git checkout f773342 + patch, deps fetched on the login node with cargo fetch).
# Usage: sbatch -o LOG build_checked.sbatch
set -euxo pipefail
cd ~/git/impg_checked
git log --oneline -1; git diff --stat
export PATH=~/.cargo/bin:/gnu/store/4bn07jsqk6lxp0qdxv7kkc3krz3afnna-cmake-3.25.1/bin:/usr/bin:/bin CARGO_TARGET_DIR=target_tux
cargo --version; rustc --version; cmake --version | head -1; cc --version | head -1; c++ --version | head -1; ldd --version | head -1
echo "$(date) build start on $(hostname)"
cargo build --release --offline -j 16
ls -la target_tux/release/impg; ldd target_tux/release/impg | grep -E 'libc|ld-linux'; target_tux/release/impg --version; md5sum target_tux/release/impg
echo "$(date) build done"
