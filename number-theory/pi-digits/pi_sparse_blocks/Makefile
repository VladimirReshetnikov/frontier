.PHONY: all verify clean

all: pi_sparse_blocks.pdf

pi_sparse_blocks.pdf: pi_sparse_blocks.tex
	tectonic -X compile pi_sparse_blocks.tex

verify:
	python3 verify.py

clean:
	rm -f pi_sparse_blocks.aux pi_sparse_blocks.log pi_sparse_blocks.out pi_sparse_blocks.toc pi_sparse_blocks.xdv
