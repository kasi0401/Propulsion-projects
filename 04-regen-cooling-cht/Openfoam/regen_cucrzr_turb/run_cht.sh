#!/usr/bin/env bash
set -e
source /opt/openfoam14/etc/bashrc
cd "$(dirname "$0")"
blockMesh
splitMeshRegions -cellZones all -defaultRegion fluid -overwrite
foamMultiRun
