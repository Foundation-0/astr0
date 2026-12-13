export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
RELEASE := -O3 -fno-tree-vectorize
SANITIZE := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
            -fno-omit-frame-pointer -fno-pie -no-pie
NATIVE := native/verify.c native/vector.h

.PHONY: check python native sanitize bench regenerate clean
check: python native sanitize

python:
	sha256sum -c SHA256SUMS
	$(PYTHON) -I -B generate.py --check
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B generate.py --check
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error generate.py --check
	$(PYTHON) -I -B -W error verify.py

build:
	mkdir -p $@

build/verify: $(NATIVE) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(RELEASE) native/verify.c $(LDFLAGS) -o $@

build/sanitize: $(NATIVE) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SANITIZE) native/verify.c $(LDFLAGS) -o $@

native: build/verify
	./build/verify

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

bench: build/verify
	./build/verify --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py

clean:
	rm -f build/verify build/sanitize
