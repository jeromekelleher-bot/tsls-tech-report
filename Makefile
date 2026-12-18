.DEFAULT_GOAL := paper.pdf
PYTHON := uv run --locked python
NAMES := viterbi imputation phasing joint threading assays
FIGURES := $(addprefix figures/,$(addsuffix .pdf,$(NAMES)))
.PHONY: figures test summarise check-canadian clean

ifneq ($(wildcard plot_data/matching.csv),)
FIGURES += figures/matching.pdf
figures/matching.pdf: plot_data/matching.csv
endif

paper.pdf: paper.tex paper.bib $(FIGURES) figures/rice-rows.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex

figures: $(FIGURES)

figures/rice-rows.tex: src/plot.py plot_data/benchmarks.csv pyproject.toml uv.lock
	$(PYTHON) src/plot.py tables

figures/assays.pdf: plot_data/array_qc.csv

figures/%.pdf: src/plot.py plot_data/benchmarks.csv pyproject.toml uv.lock
	$(PYTHON) src/plot.py $*

test:
	uv run --locked --extra legacy pytest -q

summarise:
	OPENBLAS_NUM_THREADS=1 $(PYTHON) src/summarise.py data/work/runs/*

check-canadian:
	$(PYTHON) src/prepare.py

clean:
	latexmk -C paper.tex
	rm -f $(FIGURES) figures/rice-rows.tex
