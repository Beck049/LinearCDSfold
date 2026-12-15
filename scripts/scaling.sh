#!/bin/bash
# Strong-scaling experiments for the pthread exact DP (linear mode, LD objective, lambda = 2).
# Usage: scripts/scaling.sh [output_dir]        (run from the repository root, after `make`)
# Writes <output_dir>/scaling.csv, <output_dir>/sched.csv, <output_dir>/serial.csv
# and per-anti-diagonal timings <output_dir>/diag_<seq>_p<threads>.csv
OUT=${1:-scaling_results}
SEQS="B0BLK7 P0AC51 O95229 Q2TBH8"
THREADS="1 2 4 6 8 12 16 24"
REPS=3
mkdir -p "$OUT"
TMP=$(mktemp -d)

# run <seq> <extra args...> -> "total,init,run,export,compute_sum,wait_sum,compute_max"
run() {
    local seq=$1; shift
    ./LinearCDSfold -l 2 -O LD "$@" -o $TMP/o.txt -f $TMP/o.csv dataset/$seq.fasta 2>&1 | tr '\r' '\n' > $TMP/log
    local total=$(grep -m1 "Total runtime" $TMP/log | awk '{print $3}')
    local ps=$(grep -m1 "^\[pstat\]" $TMP/log)
    local f; local line="$total"
    for f in init run export compute_sum wait_sum compute_max; do
        line="$line,$(echo "$ps" | tr ' ' '\n' | grep "^$f=" | cut -d= -f2)"
    done
    echo "$line"
}

# 1. thread sweep: unpinned / one thread per physical core first / SMT siblings first
echo "seq,pin,threads,rep,total,init,run,export,compute_sum,wait_sum,compute_max" > $OUT/scaling.csv
for seq in $SEQS; do
    for pin in 0 1 2; do
        for t in $THREADS; do
            for r in $(seq $REPS); do
                echo "$seq,$pin,$t,$r,$(run $seq -p $t -pstat -pin $pin)" >> $OUT/scaling.csv
            done
        done
    done
    echo "sweep done: $seq"
done

# 2. scheduling policy (12 threads, one per physical core)
echo "seq,sched,threads,rep,total,init,run,export,compute_sum,wait_sum,compute_max" > $OUT/sched.csv
for seq in $SEQS; do
    for r in $(seq $REPS); do
        echo "$seq,static,12,$r,$(run $seq -p 12 -pstat -pin 1 -psched static)" >> $OUT/sched.csv
        for c in 1 4 16 64; do
            echo "$seq,dynamic-$c,12,$r,$(run $seq -p 12 -pstat -pin 1 -pchunk $c)" >> $OUT/sched.csv
        done
        echo "$seq,dynamic-auto,12,$r,$(run $seq -p 12 -pstat -pin 1)" >> $OUT/sched.csv
    done
done
echo "sched done"

# 3. per-anti-diagonal timings
for seq in $SEQS; do
    for t in 1 12 24; do
        run $seq -p $t -pin 1 -pdiag $OUT/diag_${seq}_p$t.csv > /dev/null
    done
done

# 4. original serial code (one run each)
echo "seq,total" > $OUT/serial.csv
for seq in $SEQS; do
    echo "$seq,$(run $seq | cut -d, -f1)" >> $OUT/serial.csv
done
echo "all done"
rm -rf $TMP
