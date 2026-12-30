#!/bin/sh
# Run as a non-root user inside Debian bookworm-slim with a private /tmp.
# stdout is a tar stream; only APT's verified packages leave this container.
set -eu
test "$(id -u)" != 0
cd /tmp
mkdir -p lists/partial archives/partial
cat >sources.list <<'EOF'
deb [signed-by=/usr/share/keyrings/debian-archive-keyring.gpg] http://deb.debian.org/debian bookworm main
deb [signed-by=/usr/share/keyrings/debian-archive-keyring.gpg] http://deb.debian.org/debian bookworm-updates main
deb [signed-by=/usr/share/keyrings/debian-archive-keyring.gpg] http://deb.debian.org/debian-security bookworm-security main
EOF
cat >apt.conf <<'EOF'
Dir::Etc::sourcelist "/tmp/sources.list";
Dir::Etc::sourceparts "-";
Dir::State::lists "/tmp/lists";
Dir::Cache::archives "/tmp/archives";
Dir::State::extended_states "/tmp/extended_states";
Acquire::Languages "none";
Acquire::Retries "0";
Acquire::http::Timeout "45";
APT::Update::Error-Mode "any";
Debug::NoLocking "true";
EOF
apt-get -c /tmp/apt.conf update >&2
set -- -c /tmp/apt.conf --download-only --no-install-recommends --yes install \
    g++ libceres-dev libopencv-core-dev libopencv-imgproc-dev
apt-get "$@" --print-uris >plan || { cat plan >&2; exit 1; }
awk '/^\047/ { sum+=$3 } END { print "Planned package bytes:",sum; exit !(sum>0 && sum<170000000) }' plan >&2
apt-get "$@" >&2
cd archives
sha256sum ./*.deb >packages.sha256
tar cf - packages.sha256 ./*.deb
