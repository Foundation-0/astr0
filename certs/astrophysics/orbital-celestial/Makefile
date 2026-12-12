.DEFAULT_GOAL := all
.NOTPARALLEL:
.DELETE_ON_ERROR:

export OMP_NUM_THREADS := 1
export WEIGHTS := 0
PYTHON ?= python3
PYFLAGS ?= -I -B
PY = $(PYTHON) $(PYFLAGS)
STRICT = -std=c11 -O3 -Wall -Wextra -Werror -pedantic
SAN = -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
LIB = build/liborbital.so
ANALYTIC = csrc/cert.c csrc/form.c
SOURCES = $(ANALYTIC) csrc/lattice.c

.PHONY: all check test r4 verify unit mutations corruptions sanitize benchmark generate \
        manifest checksums clean

all: $(LIB)

build:
	mkdir -p $@

$(LIB): $(SOURCES) csrc/cert.h csrc/lattice.h Makefile | build
	$(CC) $(STRICT) -fPIC -shared $(SOURCES) -o $@

build/check-lattice: csrc/lattice.c csrc/lattice.h Makefile | build
	$(CC) $(STRICT) $(SAN) -DSELFTEST csrc/lattice.c -o $@

build/check-certs: $(ANALYTIC) csrc/cert.h tests/check_certs.c Makefile | build
	$(CC) $(STRICT) $(SAN) -Icsrc $(ANALYTIC) tests/check_certs.c -o $@

sanitize: build/check-lattice build/check-certs
	./build/check-lattice
	./build/check-certs

verify: $(LIB)
	$(PY) src/certify.py

unit: $(LIB)
	$(PY) -m unittest discover -s tests

mutations: $(LIB)
	$(PY) tests/mutations.py

corruptions: $(LIB)
	$(PY) tests/corruptions.py

benchmark: $(LIB)
	$(PY) tools/benchmark.py
	@cat build/benchmark.txt

generate: $(LIB)
	$(PY) src/certify.py --generate

test: verify unit mutations corruptions

r4: $(LIB)
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		$(MAKE) --no-print-directory PYFLAGS="$$flags" test benchmark; \
	done

# Hash exactly the tracked payload. A manifest cannot contain its own digest.
manifest: | build
	git ls-files -z -- . ':!SHA256SUMS' > build/files
	xargs -0 sha256sum < build/files > build/sums
	mv build/sums SHA256SUMS

checksums: | build
	sha256sum --strict --check SHA256SUMS
	@if test -e .git; then \
		git ls-files -- . ':!SHA256SUMS' > build/tracked && \
		cut -c67- SHA256SUMS | diff -u build/tracked -; \
	fi

check: checksums sanitize r4

clean:
	rm -rf build
