PYTHON = python3

NOTEBOOKS = scripts_genec_started.ipynb scripts_test_model.ipynb

.PHONY: all convert plots clean

all: convert plots

convert:
	$(PYTHON) converter.py

plots:
	jupyter nbconvert --to notebook --execute scripts_genec_started.ipynb --inplace
	jupyter nbconvert --to notebook --execute scripts_test_model.ipynb --inplace

clean:
	rm -rf __pycache__