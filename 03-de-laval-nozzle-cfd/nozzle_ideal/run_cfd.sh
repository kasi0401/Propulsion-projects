#!/usr/bin/env bash
set -e
source /opt/openfoam14/etc/bashrc
cd "$(dirname "$0")"
foamRun
foamPostProcess -func sampleCenterline -latestTime
