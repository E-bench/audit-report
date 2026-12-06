#!/usr/bin/env bash
# Clone the two programs and the fuzzers at the exact commits used, into $SRF/src. Needs network access.
source "$(dirname "$0")/env.sh"
set -e
get() {  # get <dir> <url> <commit>
  [ -d $SRF/src/$1/.git ] || git clone -q $2 $SRF/src/$1
  git -C $SRF/src/$1 fetch -q origin $3 2>/dev/null || true
  git -C $SRF/src/$1 checkout -q $3
  echo "$1 $(git -C $SRF/src/$1 rev-parse HEAD)"
}
get STAR           https://github.com/alexdobin/STAR.git            b1edc1208d91a53bf40ebae8669f71d50b994851  # 2.7.11b
get rustar-aligner https://github.com/scverse/rustar-aligner.git    32fbbc13f6355675dfe87bcced2df04c855ffdd4
get AFLplusplus    https://github.com/AFLplusplus/AFLplusplus.git   5f81f2ac530377d605d0cb0793fa43854766517a  # 5.04a
get LibAFL         https://github.com/AFLplusplus/LibAFL.git        8cff4abf9e17ecde46365043b1c6ff2395771fbf  # 0.16.1
get honggfuzz      https://github.com/google/honggfuzz.git          940b958dfeb6f9131fd846cae31fcc0fe996ae98
# rustar is built with --locked --offline later: fetch its crates now
( cd $SRF/src/rustar-aligner && cargo fetch --locked )
