all: main.pdf

tables/numbers.tex: scripts/make_tables.py scripts/make_de_tables.py
	python3 -I scripts/make_tables.py
	python3 -I scripts/make_de_tables.py

main.pdf: main.tex sections/*.tex references.bib tables/numbers.tex
	latexmk -pdf -interaction=nonstopmode main.tex

clean:
	latexmk -C
