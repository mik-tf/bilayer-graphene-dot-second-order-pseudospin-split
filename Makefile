PYTHON ?= python3
MDTEXPDF ?= mdtexpdf
PAPER_PDF := bilayer-graphene-dot-second-order-pseudospin-split.pdf

.PHONY: all exact check symbolic figures pdf lean sums verify-sums clean

all: exact check symbolic figures pdf

exact: results/exact_identities.txt

results/exact_identities.txt: code/exact_identities.py
	@mkdir -p results
	$(PYTHON) -B $< > $@
	@tail -n 1 $@

check: results/verify_bilayer_dot.txt

results/verify_bilayer_dot.txt: code/verify_bilayer_dot.py
	@mkdir -p results
	$(PYTHON) -B $< > $@
	@tail -n 1 $@

symbolic: results/symbolic_check.txt

results/symbolic_check.txt: code/symbolic_check.py
	@mkdir -p results
	$(PYTHON) -B $< > $@
	@tail -n 1 $@

figures:
	$(PYTHON) -B code/make_figures.py

pdf: $(PAPER_PDF) intro/intro.pdf

$(PAPER_PDF): paper.md $(wildcard figures/*.pdf)
	$(MDTEXPDF) convert --read-metadata $< $@

intro/intro.pdf: intro/intro.md $(wildcard figures/*.png)
	cd intro && $(MDTEXPDF) convert --read-metadata intro.md intro.pdf

lean:
	cd lean && lake build && lake env lean AxiomsCheck.lean && (ulimit -s unlimited && lake env leanchecker BilayerDot.Core) && lean-challenge-check Challenge.lean --json

sums:
	find release paper.md $(PAPER_PDF) intro code figures lean/BilayerDot lean/BilayerDot.lean lean/Challenge.lean lean/AxiomsCheck.lean lean/lakefile.lean lean/lean-toolchain lean/lake-manifest.json results -maxdepth 2 -type f ! -name SHA256SUMS ! -name '*.pyc' | LC_ALL=C sort | xargs sha256sum > results/SHA256SUMS

verify-sums:
	sha256sum -c --quiet results/SHA256SUMS

clean:
	rm -f $(PAPER_PDF) intro/intro.pdf
