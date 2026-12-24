CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
PYTHON ?= python3
BUILD := build
PDF := output/pdf/atg-collatz.pdf

.PHONY: check reproduce note all
all: check note
check:
	$(PYTHON) src/check_collatz.py

$(BUILD):
	mkdir -p $@

$(BUILD)/%: src/%.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

reproduce: $(BUILD)/address_moments $(BUILD)/count_windows
	$(BUILD)/address_moments 22 > $(BUILD)/address_counts.csv
	$(BUILD)/count_windows 34 > $(BUILD)/window_counts.csv
	$(PYTHON) src/compare_data.py
	$(PYTHON) src/check_collatz.py

$(BUILD)/addresses.pdf: src/plot_addresses.py data/address_counts.csv | $(BUILD)
	$(PYTHON) src/plot_addresses.py

note: $(PDF)

$(PDF): note/atg-collatz.tex $(BUILD)/addresses.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/atg-collatz.pdf $@
