# builds the programs into ../run
cd "$(dirname "$0")"; F="-O3 -march=native"
for d in 2 3 4; do
  for p in climb smcs shape; do g++ $F -DDIM=$d -o ../run/$p$d $p.cpp & done
  g++ -O2 -march=native -DDIM=$d -o ../run/replay$d replay.cpp -lquadmath &
done
for d in 2 3; do g++ $F -DDIM=$d -o ../run/brute$d brute.cpp & done
wait
