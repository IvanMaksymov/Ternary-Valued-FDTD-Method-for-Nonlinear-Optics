#!/bin/sh
# revision_runs.sh -- every C run behind the revision's error budget.
#
#   sh golden/revision_runs.sh          (about 25 min on two cores)
#   python3 host/revision_analyse.py    (prints every table)
#
# Each run holds the physical time fixed, T = 3125 (48.8 pump periods),
# exactly as `make sweep-c`.  Output: build/rev/<tag>.txt (probe record)
# and build/rev/b_<tag>/params.vh.  Tags:
#   t<mc>        shipped scheme, S = 2^(mc-18)
#   s<k>_<mc>    the same with encoder seed k (1..3)
#   b0_<mc>      beta = 0, the linear control
#   fr<mc>       float reference reads the same 64-bucket Kerr table
#   m20_<mc>     M = 2^20 instead of 2^18 (coefficient resolution)
#   fx<mc>       conventional fixed point alongside (8th column)
#   dc<D>        float reference started with a static field D
set -e
mkdir -p build/rev
{
for mc in 7 8 9 10 11 12 13; do
    echo "t$mc 18 $mc"
    echo "b0_$mc 18 $mc -DBETA_NUM=0"
    echo "fr$mc 18 $mc -DFLOAT_ROM"
    for k in 1 2 3; do echo "s${k}_$mc 18 $mc -DESEED=$k"; done
done
for mc in 9 10 11 12; do echo "m20_$mc 20 $mc"; done
for mc in 10 12 13 14 15 16 17; do echo "fx$mc 18 $mc -DLUT_LOG=7 -DFIXED_BASELINE"; done
for D in 0.001 0.003 0.01; do echo "dc$D 18 10 -DFLOAT_DC=$D"; done
} > build/rev/jobs.txt

# Two at a time, the slowest first.  Run time is set by the step count,
# 3125 * 2^(m_log - mc_log), so sort on m_log - mc_log, largest first.
awk '{ print ($2 - $3), $0 }' build/rev/jobs.txt | sort -k1,1 -n -r | cut -d' ' -f2- |
xargs -P 2 -L 1 sh -c 'tag=$0; ml=$1; mc=$2; shift 2
    ns=$(( 3125 << (ml - mc) ))
    mkdir -p build/rev/b_$tag
    gcc -O3 -Wall -DM_LOG=$ml -DMC_LOG=$mc -DNSTEP=$ns \
        -DBUILD_DIR="\"build/rev/b_$tag\"" "$@" \
        -o build/rev/b_$tag/gold golden/fdtd1d_golden.c -lm
    build/rev/b_$tag/gold build/rev/$tag.txt - - > build/rev/b_$tag/report.txt
    echo "done $tag"'
echo "all revision runs done: build/rev/"
