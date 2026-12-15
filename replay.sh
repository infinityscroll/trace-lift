#!/bin/sh
# Regenerate the five arithmetic logs, stopping at the first difference.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
mkdir -p build
check_log() {
    stem=$1
    shift
    echo "Recomputing $stem.log"
    "$@" >"build/$stem.log"
    diff -u "$stem.log" "build/$stem.log"
    echo "Matched $stem.log"
}
check_log orbit_counts nice -n 17 python3 -B count_orbits.py
check_log example4096 nice -n 17 python3 -B example4096.py
check_log binary_bel nice -n 17 python3 -B binary_bel.py
check_log bel_certificates nice -n 17 python3 -B bel_certificates.py
check_log verified sh verify.sh
echo 'All five arithmetic logs match.'
