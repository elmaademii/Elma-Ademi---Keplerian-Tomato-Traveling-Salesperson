#!/bin/bash
# run_chunk.sh INSTANCA PJESA NR_PJESEVE MINUTA
# Provon kombinime parametrash (çdo i NR_PJESEVE-ti, duke filluar nga PJESA), për secilin: beam search ->
# kërkim lokal me dritare -> kontroll. Ruan më të mirën te out/best_<instanca>_<pjesa>.json.
inst=$1; chunk=$2; nchunks=$3; minutes=${4:-330}
T=$(nproc); mkdir -p out
best=1e9; i=0; end=$((SECONDS + minutes*60))
log=out/log_${inst}_${chunk}.txt; : > $log
for B in 24 60 150 400; do for sg in 1 0 -1; do for al in 4 20; do for lam in 0.5 0.25 1.0; do for gth in 4 2 8; do for plan in 0 1; do
  [ "$sg" = "0" ] && [ "$al" = "20" ] && continue
  i=$((i+1)); [ $(( (i-1) % nchunks )) -ne $chunk ] && continue
  [ $SECONDS -ge $end ] && break 6
  cfg="$B 6 60 $plan $T $lam 2 $gth"; tag="c$i"
  PH_SIGN=$sg PH_ALPHA=$al timeout $(( end - SECONDS + 5 )) ./solver problems/$inst.kttsp out/$tag.json $cfg 2>>out/solver_$chunk.err || continue
  timeout $(( end - SECONDS + 5 )) ./improve problems/$inst.kttsp out/$tag.json out/${tag}_i.json 5 3 60 2>/dev/null || cp out/$tag.json out/${tag}_i.json
  res=$(./check problems/$inst.kttsp out/${tag}_i.json)
  echo "$inst cfg#$i [B=$B sign=$sg alpha=$al lam=$lam gthr=$gth plan=$plan] -> $res" | tee -a $log
  set -- $res
  if [ "$1" = "VALID" ] && awk "BEGIN{exit !($2 < $best)}"; then best=$2; cp out/${tag}_i.json out/best_${inst}_${chunk}.json; fi
  rm -f out/$tag.json out/${tag}_i.json
  set -- $inst $chunk $nchunks $minutes
done; done; done; done; done; done
echo "MË E MIRA $inst pjesa $chunk: $best" | tee -a $log
