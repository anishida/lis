#!/usr/bin/env bash
# The build tools are Ubuntu packages. Do not query optional vendor APT
# repositories installed on hosted runners (their availability is unrelated
# to building LIS). Keep signature verification and fail on Ubuntu errors.
set -euo pipefail

if [[ -r /etc/apt/sources.list.d/ubuntu.sources ]]; then
    sources=/etc/apt/sources.list.d/ubuntu.sources
elif [[ -r /etc/apt/sources.list ]]; then
    sources=/etc/apt/sources.list
else
    echo "Ubuntu APT sources not found" >&2
    exit 1
fi

apt_options=(-o "Dir::Etc::sourcelist=$sources" -o Dir::Etc::sourceparts=-)
sudo apt-get "${apt_options[@]}" -o APT::Update::Error-Mode=any update
sudo apt-get "${apt_options[@]}" install -y build-essential autoconf automake libtool libtool-bin
