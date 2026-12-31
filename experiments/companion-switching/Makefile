CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3 -Wall -Wextra
PYTHON ?= python3

.PHONY: check reproduce paper

check:
	$(PYTHON) verify.py

build/scan: switch.cpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@ -lgmpxx -lgmp

build/controls: controls.cpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@

reproduce: build/scan build/controls
	build/scan > census.txt
	build/controls
	$(PYTHON) verify.py

common.pdf: diagram.py
	$(PYTHON) diagram.py

paper: common.pdf
	mkdir -p build
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build switching.tex
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build switching.tex
