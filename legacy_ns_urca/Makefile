CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -Wpedantic
.PHONY: all test campaign check plots reproduce clean
all: solver
solver: solver.cpp
	$(CXX) $(CXXFLAGS) $< -o $@
test: solver
	./solver test
campaign: solver
	mkdir -p results
	./solver sequence 400 > results/sequence.csv
	OPENBLAS_NUM_THREADS=1 python3 run_campaign.py
check: campaign
	OPENBLAS_NUM_THREADS=1 python3 validate.py
plots: check
	python3 plots.py
reproduce: test plots
clean:
	rm -f solver
