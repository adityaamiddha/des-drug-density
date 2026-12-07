PYTHON ?= python

.PHONY: all data tables figures test clean

all: data tables figures test

data:
	$(PYTHON) -m desdensity.data --validate

tables:
	$(PYTHON) -m desdensity.run_all --tables

figures:
	$(PYTHON) -m desdensity.run_all --figures

test:
	$(PYTHON) -m pytest -q

# Keeps the authors' hand-drawn Fig. 1 (fig_workflow.png).
clean:
	rm -rf results/tables/* results/figures/fig_density.* results/figures/fig_families.* results/figures/fig_mc.*
