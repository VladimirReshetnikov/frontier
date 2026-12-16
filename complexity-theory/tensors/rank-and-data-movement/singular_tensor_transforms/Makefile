.PHONY: all check figures clean
all:
	python3 build.py
check:
	python3 code/verify.py
	python3 code/taxonomy_check.py
figures:
	python3 make_figures.py
clean:
	rm -f singular_tensor_transforms.aux singular_tensor_transforms.log singular_tensor_transforms.out singular_tensor_transforms.toc

