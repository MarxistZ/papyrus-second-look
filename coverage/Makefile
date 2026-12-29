CXX = /usr/bin/clang++
PYTHON = python3
export TMPDIR := $(CURDIR)/.build
export PYTHONDONTWRITEBYTECODE := 1
FLAGS = -std=c++20 -Wall -Wextra -Werror -ffp-contract=off

.PHONY: all fetch test sanitize verify bundle fetch-ct probe verify-ct
all: .build/cover

.build:
	mkdir -p $@

.build/cover: cover.cpp | .build
	$(CXX) $(FLAGS) -O3 $< -o $@

.build/checked: cover.cpp | .build
	$(CXX) $(FLAGS) -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all $< -o $@

fetch:
	$(PYTHON) -B surfaces.py --fetch

test: .build/cover
	$(PYTHON) -B test_cover.py

sanitize: .build/checked
	$(PYTHON) -B test_cover.py --checked

verify: .build/cover
	$(PYTHON) -B experiment.py --check

fetch-ct: fetch
	$(PYTHON) -B inputs_ct.py --fetch

probe: .build/cover | .build
	$(PYTHON) -B inputs_ct.py --check-headers
	$(CXX) $(FLAGS) -O3 -I.data/villa upstream_probe.cpp -o .build/upstream_probe

verify-ct: probe
	$(PYTHON) -B compare_ct.py --check

bundle:
	$(PYTHON) -B -m zipfile -c papyrus-cover.zip Makefile README.md \
	    cover.cpp surfaces.py voxelize.py check_witness.py test_cover.py experiment.py \
	    samples.json evidence.json axial.png inputs_ct.py upstream_probe.cpp compare_ct.py \
	    ct_evidence.json ct_comparison.png
	$(PYTHON) -B -m zipfile -t papyrus-cover.zip
