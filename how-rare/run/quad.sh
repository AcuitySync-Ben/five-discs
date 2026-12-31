# replay all saved throws in quadruple precision
cd "$(dirname "$0")"; mkdir -p quad
for f in oldsmp/*.smp new/*.smp set/*.smp off/*.smp off2/*.smp; do
  [ -s "$f" ] || continue; b=$(basename $f .smp); o=quad/$(dirname $f)_$b.txt; t=${f%.smp}.txt
  [ -s $o ] && continue
  case $f in oldsmp/*) ;; *) grep -q '^end' $t 2>/dev/null || continue;; esac
  d=${b:1:1}; n=${b:4:1}; nice -n 12 ./replay$d $n < $f > $o
done
cat quad/*.txt | grep throws | awk '{for(i=1;i<=NF;i++){if($i=="throws")a+=$(i+1);if($i=="saved"&&$(i+1)=="count")b+=$(i+2);if($i=="quad"&&$(i+1)~/^[0-9]+,$/)c+=$(i+1)}}END{print a,b,c}'
