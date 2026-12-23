#!/usr/bin/env bash
# Build the helper binaries used by the robustness runs (outputs are git-ignored).
#   danbing-tk-uniqsem: tools/danbing-tk (commit e8092ee) with one change, the semaphore-name seed
#     srand(time(NULL)) -> srand(time(NULL) ^ (getpid() << 8)), so concurrent runs that reach it in the same
#     second no longer share POSIX semaphores (which crashed or hung them). Output verified identical.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../../.." && pwd)
T=$REPO/tools/danbing-tk
P=/data/miniconda3/envs/vntr_benchmark
cd "$HERE"
gcc -O2 -o crcthin crcthin.c -lz
gcc -O2 -I$P/include -L$P/lib -Wl,-rpath,$P/lib -o crcthin_bam crcthin_bam.c -lhts -lz
gcc -O2 -pthread -o membuf membuf.c
{ echo '#include <unistd.h>  // robustness patch (getpid)'
  sed 's/srand (time(NULL));/srand (time(NULL) ^ ((unsigned) getpid() << 8));  \/\/ robustness patch: unique semaphore names/' \
      "$T/src/aQueryFasta_thread.cpp"; } > danbing_uniqsem.cpp
grep -q "robustness patch: unique semaphore names" danbing_uniqsem.cpp
g++ -pthread -std=c++11 -I "$T/include" -I "$T/include/eigen3" -I "$T/src" -O3 -o danbing-tk-uniqsem danbing_uniqsem.cpp
echo built
