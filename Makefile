CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
PYTHON ?= python3
BUILD := build
PDF := output/pdf/atg-collatz.pdf
FOLLOWUP := output/pdf/shift-overlap.pdf
CANCELLATION := output/pdf/cancellation.pdf
LIFT := output/pdf/lifted-cancellation.pdf
ENDPOINTS := output/pdf/endpoint-collisions.pdf

.PHONY: check reproduce reproduce-overlap reproduce-profile reproduce-intersections reproduce-lift reproduce-endpoints note followup cancellation lift endpoints all
all: check note
check:
	$(PYTHON) src/check_collatz.py
	$(PYTHON) src/check_overlap.py
	$(PYTHON) src/check_cancellation.py
	$(PYTHON) src/check_lift.py
	$(PYTHON) src/check_endpoints.py

$(BUILD):
	mkdir -p $@

$(BUILD)/%: src/%.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD)/rank_prefix $(BUILD)/address_moments $(BUILD)/lifted_ranks: src/ntt.hpp
$(BUILD)/overlap_counts: CXXFLAGS += -march=native

reproduce-overlap: $(BUILD)/rank_prefix $(BUILD)/overlap_counts
	$(PYTHON) src/weight_bounds.py > $(BUILD)/weight_bounds.csv
	cmp data/weight_bounds.csv $(BUILD)/weight_bounds.csv
	$(PYTHON) src/rank_profile.py --signed $(BUILD)/signed_profile.csv > $(BUILD)/rank_profile.csv
	head -n 55 data/rank_profile.csv | cmp - $(BUILD)/rank_profile.csv
	head -n 52 data/signed_profile.csv | cmp - $(BUILD)/signed_profile.csv
	$(BUILD)/overlap_counts 19 12 86 45 > $(BUILD)/overlap_19_12.csv
	cmp data/overlap_19_12.csv $(BUILD)/overlap_19_12.csv
	$(PYTHON) src/check_overlap.py --binaries

reproduce-profile: $(BUILD)/rank_prefix
	$(PYTHON) src/rank_profile.py --full --signed $(BUILD)/full_signed.csv > $(BUILD)/full_profile.csv
	cmp data/rank_profile.csv $(BUILD)/full_profile.csv
	cmp data/signed_profile.csv $(BUILD)/full_signed.csv

reproduce-intersections: $(BUILD)/large_intersections $(BUILD)/rank_prefix
	$(BUILD)/large_intersections 19 12 > $(BUILD)/large_intersections.csv
	cmp data/large_intersections_19_12.csv $(BUILD)/large_intersections.csv
	$(PYTHON) src/check_cancellation.py --binaries

reproduce-lift: $(BUILD)/lifted_ranks
	$(PYTHON) src/lifted_profile.py > $(BUILD)/lifted_profile.csv
	cmp data/lifted_profile.csv $(BUILD)/lifted_profile.csv
	$(PYTHON) src/check_lift.py --binaries

reproduce-endpoints: $(BUILD)/endpoint_arcs $(BUILD)/endpoint_collisions
	$(PYTHON) src/endpoint_arcs.py --arcs $(BUILD)/endpoint_arcs.csv > $(BUILD)/prefix_bounds.csv
	cmp data/prefix_bounds.csv $(BUILD)/prefix_bounds.csv
	cmp data/endpoint_arcs.csv $(BUILD)/endpoint_arcs.csv
	echo m,k,h,starts,X,occupancy,classes > $(BUILD)/endpoint_collisions.csv
	$(BUILD)/endpoint_collisions 19 12 18 >> $(BUILD)/endpoint_collisions.csv
	$(BUILD)/endpoint_collisions 30 19 28 >> $(BUILD)/endpoint_collisions.csv
	$(BUILD)/endpoint_collisions 38 24 36 >> $(BUILD)/endpoint_collisions.csv
	cmp data/endpoint_collisions.csv $(BUILD)/endpoint_collisions.csv
	$(PYTHON) src/check_endpoints.py --binaries

reproduce: reproduce-overlap reproduce-profile reproduce-intersections reproduce-lift $(BUILD)/address_moments $(BUILD)/count_windows
	$(MAKE) reproduce-endpoints
	$(BUILD)/address_moments 22 > $(BUILD)/address_counts.csv
	$(BUILD)/count_windows 34 > $(BUILD)/window_counts.csv
	$(PYTHON) src/compare_data.py
	$(PYTHON) src/check_collatz.py

$(BUILD)/addresses.pdf: src/plot_addresses.py data/address_counts.csv | $(BUILD)
	$(PYTHON) src/plot_addresses.py

note: $(PDF) followup cancellation lift endpoints

endpoints: $(ENDPOINTS)

$(BUILD)/endpoint-plot.pdf: src/plot_endpoints.py data/prefix_bounds.csv | $(BUILD)
	$(PYTHON) src/plot_endpoints.py

$(ENDPOINTS): note/endpoint-collisions.tex $(BUILD)/endpoint-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/endpoint-collisions.pdf $@

lift: $(LIFT)

$(BUILD)/lift-plot.pdf: src/plot_lift.py data/lifted_profile.csv | $(BUILD)
	$(PYTHON) src/plot_lift.py

$(LIFT): note/lifted-cancellation.tex $(BUILD)/lift-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/lifted-cancellation.pdf $@

cancellation: $(CANCELLATION)

$(BUILD)/cancellation-plot.pdf: src/plot_cancellation.py data/signed_profile.csv | $(BUILD)
	$(PYTHON) src/plot_cancellation.py

$(CANCELLATION): note/cancellation.tex $(BUILD)/cancellation-plot.pdf | $(BUILD)
	mkdir -p output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=$(BUILD) $<
	cp $(BUILD)/cancellation.pdf $@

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
