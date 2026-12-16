TEX = rational_initial_segments

.PHONY: all clean

all: $(TEX).pdf

$(TEX).pdf: $(TEX).tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error $(TEX).tex

clean:
	latexmk -c $(TEX).tex
