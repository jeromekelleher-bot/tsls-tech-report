.DEFAULT_GOAL := paper.pdf
PYTHON := uv run --locked python
NAMES := viterbi matching imputation phasing joint assays maf rice-maf
NAMES += rice rice-phasing rice-joint
NAMES += phasing-rank models rice-matching-draft rice-parameters
NAMES += matching-scale human-inference rice-inference
FIGURES := $(addprefix figures/,$(addsuffix .pdf,$(NAMES)))
.PHONY: figures lean test summarise check-canadian clean

TABLES := figures/rice-rows.tex figures/rice-cost-rows.tex figures/maf-human-rows.tex figures/maf-rice-rows.tex

paper.pdf: paper.tex paper.bib $(FIGURES) $(TABLES)
	latexmk -g -pdf -interaction=nonstopmode -halt-on-error paper.tex

figures: $(FIGURES)

.PHONY: drafts
drafts: figures $(TABLES)
	$(PYTHON) src/draft_data.py
	$(PYTHON) src/plot.py rice-matching-draft
	cd figures && pdfunite viterbi.pdf matching.pdf rice-matching-draft.pdf \
		imputation.pdf maf.pdf rice.pdf rice-maf.pdf models.pdf phasing.pdf \
		rice-phasing.pdf joint.pdf phasing-rank.pdf rice-joint.pdf assays.pdf drafts.pdf

$(TABLES) &: src/plot.py plot_data/pinned/derived/predictions.csv $(wildcard plot_data/*.csv plot_data/*/*.csv) pyproject.toml uv.lock
	$(PYTHON) src/plot.py tables

# Use the committed PDFs. Rebuild a missing figure or explicitly refresh one with -B.
figures/%.pdf:
	$(PYTHON) src/plot.py $*

test:
	uv run --locked --extra legacy pytest -q

lean:
	cd lean && lake exe cache get ArgLS/Chain.lean && lake build

summarise:
	OPENBLAS_NUM_THREADS=1 uv run --locked --extra legacy python src/schedule.py --collect-only

check-canadian:
	$(PYTHON) src/prepare.py

clean:
	latexmk -C paper.tex
	rm -f $(TABLES) figures/drafts.pdf
