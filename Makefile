CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
PYTHON ?= python3
BUILD := build
PDF := output/pdf/atg-collatz.pdf
FOLLOWUP := output/pdf/shift-overlap.pdf

.PHONY: check reproduce reproduce-overlap reproduce-profile note followup all
all: check note
check:
	$(PYTHON) src/check_collatz.py
	$(PYTHON) src/check_overlap.py

$(BUILD):
	mkdir -p $@

$(BUILD)/%: src/%.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD)/rank_prefix $(BUILD)/address_moments: src/ntt.hpp
$(BUILD)/overlap_counts: CXXFLAGS += -march=native

reproduce-overlap: $(BUILD)/rank_prefix $(BUILD)/overlap_counts
	$(PYTHON) src/weight_bounds.py > $(BUILD)/weight_bounds.csv
	cmp data/weight_bounds.csv $(BUILD)/weight_bounds.csv
	$(PYTHON) src/rank_profile.py > $(BUILD)/rank_profile.csv
	head -n 55 data/rank_profile.csv | cmp - $(BUILD)/rank_profile.csv
	$(BUILD)/overlap_counts 19 12 86 45 > $(BUILD)/overlap_19_12.csv
	cmp data/overlap_19_12.csv $(BUILD)/overlap_19_12.csv
	$(PYTHON) src/check_overlap.py --binaries

reproduce-profile: $(BUILD)/rank_prefix
	$(PYTHON) src/rank_profile.py --full > $(BUILD)/full_profile.csv
	cmp data/rank_profile.csv $(BUILD)/full_profile.csv

reproduce: reproduce-overlap reproduce-profile $(BUILD)/address_moments $(BUILD)/count_windows
	$(BUILD)/address_moments 22 > $(BUILD)/address_counts.csv
	$(BUILD)/count_windows 34 > $(BUILD)/window_counts.csv
	$(PYTHON) src/compare_data.py
	$(PYTHON) src/check_collatz.py

$(BUILD)/addresses.pdf: src/plot_addresses.py data/address_counts.csv | $(BUILD)
	$(PYTHON) src/plot_addresses.py

note: $(PDF) followup

followup: $(FOLLOWUP)

$(FOLLOWUP): note/shift-overlap.tex | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/shift-overlap.pdf $@

$(PDF): note/atg-collatz.tex $(BUILD)/addresses.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/atg-collatz.pdf $@
