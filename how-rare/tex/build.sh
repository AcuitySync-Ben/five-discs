set -e
cd "$(dirname "$0")"
(cd ../run; python3 second.py > second.out; [ -n "$NOSHAPE" ] || python3 shapes.py > shapes.out; python3 gen.py > gen.out)
python3 fillin.py
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error rare-chains.tex > log; done
grep -E "Overfull|ndefined" log || true
pdfinfo rare-chains.pdf | grep Pages
