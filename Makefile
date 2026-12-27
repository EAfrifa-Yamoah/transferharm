# transferHarm: order of the analysis. Every recipe runs R scripts from analysis/.
# Run `make help` for the list. Batch results must be present under results/ for
# analyse, tables, figures and reproduce-sample (see README.md, "Batch results").

R := Rscript
S := ../results/summary

.PHONY: help install test verify pilot jobs batches check-batches analyse tables figures reproduce-sample all

help:
	@grep -E '^[a-z-]+:.*?##' $(MAKEFILE_LIST) | sed 's/:.*##/\t/'

install:  ## install the transferHarm package (marineSim 2.3.0 or later must be installed first)
	R CMD INSTALL transferHarm

test:  ## unit tests of the transferHarm package
	$(R) -e 'testthat::test_local("transferHarm")'

verify:  ## 23 checks of the two-region generator, then the positive and the negative control
	cd analysis && $(R) t00_engine_validation.R && $(R) t02_controls.R

pilot:  ## pilot scripts behind the first amendment (size of the response shift, predictor sets)
	cd analysis && $(R) t03_calibrate_response.R && $(R) t04_explore_features.R

jobs:  ## write results/jobs_all.txt, the 632 batches of the study
	cd analysis && $(R) t05_write_jobs.R

batches:  ## run every batch on one worker; resumable (about a day on two workers, see README.md)
	cd analysis && ./t13_run_jobs.sh ../results/jobs_all.txt 0 1

check-batches:  ## confirm that the 704 batch files are present
	cd analysis && $(R) t05_write_jobs.R check

analyse:  ## hypothesis tests, contrasts and summaries into results/summary/
	cd analysis && $(R) t30_analyse_harm.R E1 && $(R) t30_analyse_harm.R E1 1
	cd analysis && $(R) t32_analyse_harm_amended.R binary > $(S)/E1_amended_console.txt
	cd analysis && $(R) t32_analyse_harm_amended.R count > $(S)/C1_console.txt
	cd analysis && for e in E3 C3 E3p C3p; do $(R) t31_analyse_uq.R $$e > $(S)/$${e}_console.txt || exit 1; done

tables:  ## every manuscript and supplement table, as results/summary/manuscript_tables.md
	cd analysis && $(R) t50_manuscript_tables.R

figures:  ## every figure into figures/ (run after tables)
	cd analysis && $(R) t33_plot_harm.R 0.376 && $(R) t33_plot_harm.R 1 && $(R) t34_plot_manuscript.R
	cd analysis && $(R) t35_plot_maps.R && $(R) t36_plot_maps_by_n.R && $(R) t37_plot_schematic.R

reproduce-sample:  ## rerun a random sample of stored rows from seeds and compare
	cd analysis && $(R) t40_reproduce_sample.R 2 3 E1,E1b,E1c,E1d,E1e,E1f,C1

all: verify check-batches analyse tables figures reproduce-sample  ## everything except running the batches
