# Build the Tinker-HP manual. Warnings are errors (-W).
#   make html       every page, drafts with a banner
#   make release    HTML of a public release: draft pages left out
#   make pdf        PDF through LaTeX (xelatex)
#   make linkcheck  check external links
#   make check      what CI runs: html and pdf

SPHINXBUILD ?= sphinx-build
SPHINXOPTS  ?= -W --keep-going -n
SOURCE      := source
BUILD       := build

.PHONY: html release pdf linkcheck check clean

html:
	$(SPHINXBUILD) -b html $(SPHINXOPTS) $(SOURCE) $(BUILD)/html

release:
	$(SPHINXBUILD) -b html $(SPHINXOPTS) -t release $(SOURCE) $(BUILD)/release

pdf:
	$(SPHINXBUILD) -b latex $(SPHINXOPTS) $(SOURCE) $(BUILD)/latex
	$(MAKE) -C $(BUILD)/latex all-pdf LATEXMKOPTS="-interaction=nonstopmode -halt-on-error"

linkcheck:
	$(SPHINXBUILD) -b linkcheck $(SOURCE) $(BUILD)/linkcheck

check: html pdf

clean:
	rm -rf $(BUILD)
