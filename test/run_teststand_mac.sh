#!/bin/bash
#
# Cosmic muons through the VETO-only test stand: generate, simulate in chunks on
# several cores, merge, and write the live time.
#
#   caffeinate -i ./test/run_teststand_mac.sh NTOT CHUNK JOBS TAG SEED0
#
#   NTOT   muons to generate in total
#   CHUNK  muons per rat job (the last one takes the remainder)
#   JOBS   rat jobs in parallel
#   TAG    run name; everything goes under run/TAG/
#   SEED0  base seed; chunk i uses SEED0+i for both the muon file and rat
#
# Run it again with the same arguments and finished chunks are skipped, so Ctrl-C
# and restart cost nothing. A chunk counts as finished when its ntuple exists; it
# is moved into place only after rat exited cleanly and processed every muon.
#
# Output, all in run/TAG/:
#   ntuple/nt_<i>.root   one per chunk  (tree "output", one row per muon)
#   TAG.root             hadd of all chunks
#   summary.txt          muons generated, rate, live time, run time
#   log/ in/ mac/        chunk logs, muon files, macros
#
# Geometry what-ifs: RATSHARE_OVERRIDE=<share dir> replaces the table overlay that
# env.sh builds. Leave it unset for a normal run.

set -euo pipefail

[ $# -eq 5 ] || { sed -n '2,12p' "${BASH_SOURCE[0]}"; exit 1; }
NTOT=$1; CHUNK=$2; JOBS=$3; TAG=$4; SEED0=$5

BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="$BASE/run/$TAG"
TEMPLATE="$BASE/mac/cosmic_teststand.mac.in"
EXPECT_RATE=3111.4        # muons/s into the generation box below, from guan_muon_gen.py
NAME="$(basename "$TAG")"   # TAG may be a sub-path such as pilot/gap0
NCHUNK=$(( (NTOT + CHUNK - 1) / CHUNK ))

cd "$BASE"
# ratpac.sh reads DYLD_LIBRARY_PATH before setting it, which trips `set -u`
set +u
source env.sh >/dev/null
set -u
[ -n "${RATSHARE_OVERRIDE:-}" ] && export RATSHARE="$RATSHARE_OVERRIDE"
mkdir -p "$OUT"/{in,mac,log,ntuple}

run_chunk() {
  local i=$1
  local nt="$OUT/ntuple/nt_$i.root" log="$OUT/log/chunk_$i.log"
  [ -f "$nt" ] && return 0
  local n=$(( NTOT - i * CHUNK )); [ "$n" -gt "$CHUNK" ] && n=$CHUNK
  local in="$OUT/in/muons_$i.dat" mac="$OUT/mac/job_$i.mac"
  local t0=$SECONDS

  # The box is the one the rate and the live time refer to. z-up, nothing to rotate.
  python3 "$BASE/test/guan_muon_gen.py" "$n" --center 0 0 800 --half 2500 1800 800 \
      --seed $((SEED0 + i)) > "$in" 2> "$OUT/log/gen_$i.txt"
  local rate
  rate=$(sed -n 's/^# rate into the whole box : \([0-9.]*\) muons.*/\1/p' "$OUT/log/gen_$i.txt")
  [ -n "$rate" ] || { echo "  !! chunk $i: no rate in generator output" >&2; return 1; }

  # rat runs with an absolute input path: its working directory is not the repo.
  sed -e "s|@INPUT@|$in|" -e "s|@NEV@|$n|" -e "s|@RATE@|$rate|" \
      -e "s|@OUT@|$nt.tmp|" "$TEMPLATE" > "$mac"

  local rc=0
  ( cd "$OUT/log" && rat -s $((SEED0 + i)) -l /dev/null "$mac" ) > "$log" 2>&1 || rc=$?
  echo "WALL_S=$((SECONDS - t0))" >> "$log"

  # Exit code 0 is not enough: the generator stops quietly at end of file and
  # ratpac prints some errors without failing, so check the event count too.
  local got
  got=$(sed -n 's/^CountProc: Total # of events \([0-9]*\).*/\1/p' "$log" | tail -1)
  if [ "$rc" -ne 0 ] || [ "${got:-0}" -ne "$n" ] || [ ! -s "$nt.tmp" ] \
     || grep -qE 'Batch is interrupted|COMMAND NOT FOUND|Segmentation|Abort trap|FatalException' "$log"; then
    echo "  !! chunk $i failed (rc=$rc, events ${got:-0}/$n) -- $log" >&2
    rm -f "$nt.tmp"
    return 1
  fi
  mv "$nt.tmp" "$nt"
  echo "  chunk $i done ($n muons, $((SECONDS - t0)) s)  [$(ls "$OUT"/ntuple/nt_*.root | wc -l | tr -d ' ')/$NCHUNK]"
}
export -f run_chunk
export OUT NTOT CHUNK SEED0 BASE TEMPLATE NCHUNK

echo "$TAG: $NTOT muons, $NCHUNK chunks of $CHUNK, $JOBS jobs  ->  $OUT"
# Failed chunks are reported and left for the next invocation; the rest go on.
seq 0 $((NCHUNK - 1)) | xargs -P "$JOBS" -I{} bash -c 'run_chunk {} || true'

DONE=$(ls "$OUT"/ntuple/nt_*.root 2>/dev/null | wc -l | tr -d ' ')
if [ "$DONE" -ne "$NCHUNK" ]; then
  echo "only $DONE of $NCHUNK chunks finished; run the same command again to retry" >&2
  exit 1
fi

# Merge in chunk order
FILES=(); for i in $(seq 0 $((NCHUNK - 1))); do FILES+=("$OUT/ntuple/nt_$i.root"); done
hadd -f "$OUT/$NAME.root" "${FILES[@]}" > "$OUT/log/hadd.log" 2>&1

# Every chunk must have used the same generation box, hence the same rate.
RATES=$(sed -n 's/^# rate into the whole box : \([0-9.]*\) muons.*/\1/p' "$OUT"/log/gen_*.txt | sort -u)
CPU=$(sed -n 's/^Run time: *\([0-9.]*\) sec/\1/p' "$OUT"/log/chunk_*.log | awk '{s+=$1} END{printf "%.0f", s}')
WALL_MAX=$(sed -n 's/^WALL_S=//p' "$OUT"/log/chunk_*.log | sort -n | tail -1)
COUNTS=$(root -l -b -q -e "TFile f(\"$OUT/$NAME.root\"); TTree* t=(TTree*)f.Get(\"output\"); \
  printf(\"COUNTS %lld %lld %lld\\n\", (long long)t->GetEntries(), (long long)t->GetEntries(\"scintEdep>0\"), \
  (long long)t->GetEntries(\"mcnhits>0\"));" 2>/dev/null | sed -n 's/^COUNTS //p' || true)
read -r NGEN NSCINT NPMT <<< "$COUNTS"
RATE=$(echo "$RATES" | head -1)
LIVE=$(awk -v n="$NGEN" -v r="$RATE" 'BEGIN{printf "%.2f", n/r}')
RATEOK=OK; [ "$RATES" = "$EXPECT_RATE" ] || RATEOK="MISMATCH (expected $EXPECT_RATE, got: $(echo $RATES))"

{
  echo "tag                          $TAG"
  echo "chunks x size                $NCHUNK x $CHUNK   (seeds $SEED0 .. $((SEED0 + NCHUNK - 1)))"
  echo "generation box               center 0 0 800, half 2500 1800 800 mm"
  echo "muons generated (rows)       $NGEN   (requested $NTOT)"
  echo "rate into box [mu/s]         $RATE   [$RATEOK]"
  echo "live time [s]                $LIVE   (= generated / rate)"
  echo "muons with scint. edep > 0   $NSCINT"
  echo "muons with >=1 PMT hit       $NPMT"
  echo "total rat CPU time [s]       $CPU   (sum of chunk 'Run time')"
  echo "slowest chunk, wall [s]      $WALL_MAX"
  echo "merged file                  $OUT/$NAME.root ($(du -h "$OUT/$NAME.root" | cut -f1))"
} | tee "$OUT/summary.txt"
[ "$NGEN" -eq "$NTOT" ] || { echo "WARNING: rows ($NGEN) != requested ($NTOT)" >&2; exit 1; }
