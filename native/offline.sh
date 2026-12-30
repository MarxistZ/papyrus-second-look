#!/bin/sh
# Non-root, no network. /src is read-only. Input/output are binary pipes.
set -eu
test "$(id -u)" != 0
cd /src
sha256sum -c - >&2 <<'EOF'
098cc3f740eb9da327713fb226d2ed8e5c61ebf0100f875e3db165b587b7e376  InpaintSurface.cpp
cd3e9812d0858eb04b46f1b2bbcb4a02f0a917bad30994c12c24695253dcc008  vc/core/util/InpaintSurface.hpp
EOF
cd /tmp
tar xf /src/deps.tar
sha256sum -c --status packages.sha256
sha256sum packages.sha256 >&2
root=/tmp/root
for package in ./*.deb; do
    dpkg-deb -x "$package" "$root"
done
export PATH="$root/usr/bin:$PATH"
arch=$(g++ -dumpmachine)
lib="$root/usr/lib/$arch"
# APT omits runtime libraries already in the base image. Expose them to ld.
mkdir -p "$root/lib/$arch"
for f in /lib/"$arch"/*.so*; do
    for d in "$lib" "$root/lib/$arch"; do
        test -e "$d/${f##*/}" || ln -s "$f" "$d/"
    done
done
for f in /lib/ld-linux-*.so.*; do
    test -e "$root/lib/${f##*/}" || ln -s "$f" "$root/lib/"
done
export LD_LIBRARY_PATH="$lib:$lib/blas:$lib/lapack:$lib/atlas:$root/lib/$arch"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
if test "${1-}" = audit; then
    set -- /src/audit.cpp -Wl,--wrap=_ZN5ceres5SolveERKNS_6Solver7OptionsEPNS_7ProblemEPNS0_7SummaryE
else
    set --
fi
g++ --sysroot="$root" -std=c++17 -O2 -I/src -I"$root/usr/include/opencv4" \
    -I"$root/usr/include/eigen3" /src/bridge.cpp /src/InpaintSurface.cpp \
    "$@" -L"$lib" -lceres -lglog -lopencv_imgproc -lopencv_core -o /tmp/bridge
sha256sum /tmp/bridge >&2
exec /tmp/bridge
