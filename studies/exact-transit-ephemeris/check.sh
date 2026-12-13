#!/bin/sh
set -eu
export LC_ALL=C CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' HUP INT TERM

replay() {
    tag=$1
    shift
    echo "Python $*"
    python3 "$@" test_bounds.py
    for study in windows orbit detect; do
        python3 "$@" "$study.py" > "$tmp/$tag.$study"
        if [ "$tag" != base ]; then
            cmp "$tmp/base.$study" "$tmp/$tag.$study"
        fi
    done
}
replay base -I -B
replay optimised -I -O -B
replay warnings -I -B -W error
(cd "$tmp" && sha256sum -c -) <<'DIGESTS'
058fa86c14cd0f1849cdf8a2e1250473d5279912716e94eb63eefac5102cf7c9  base.windows
4c5e4589374ffa1acf621b979e45069684b8f26de347088c48ee2028be2cf3f2  base.orbit
39211a5ca9f65da53dfb984a88f92d4dee82f63c6e14c0b36f9ee83017188eab  base.detect
DIGESTS

build() {
    tag=$1
    shift
    gcc -std=c11 -Wall -Wextra -Wpedantic -pedantic-errors -Werror \
        -Wshadow -Wconversion -Wstrict-prototypes -Wformat=2 -Wvla \
        "$@" detect.c -o "$tmp/$tag"
    if ! "$tmp/$tag" > "$tmp/$tag.detect" 2> "$tmp/$tag.time"; then
        cat "$tmp/$tag.time" >&2
        exit 1
    fi
    cmp "$tmp/base.detect" "$tmp/$tag.detect"
    printf '%s ' "$tag"
    cat "$tmp/$tag.time"
    awk -F= '
        /^scans=1920192 ns=[0-9]+ scans\/s=[0-9]+$/ && $NF+0 >= 100000 { ok=1 }
        END { exit !(NR == 1 && ok) }
    ' "$tmp/$tag.time"
}
build fast -O3
export ASAN_OPTIONS=halt_on_error=1:detect_leaks=1
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
build sanitised -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
    -fno-omit-frame-pointer -fno-pie -no-pie

cat "$tmp/base.windows" "$tmp/base.orbit"
echo 'summary %replaced method recovered wrong-or-tied false-alarms'
grep '^summary ' "$tmp/base.detect"
echo "All replays agree."
