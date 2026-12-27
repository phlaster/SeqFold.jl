#!/usr/bin/env bash
# Pre-release validation gate for SeqFold.jl.
# Usage: bash test/gold/pre_release_check.sh
set -euo pipefail

JULIA_BIN="${JULIA:-julia}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

run_julia() {
    echo "+ $JULIA_BIN --startup-file=no --project=. $*"
    "$JULIA_BIN" --startup-file=no --project=. "$@"
}

run_julia -e 'using Pkg; Pkg.test()'

for check in \
    test/gold/layer1_constants/checks/check_nndb_turner2004.jl \
    test/gold/layer1_constants/checks/check_santalucia2004_dna.jl \
    test/gold/layer1_constants/checks/check_santalucia_peyret2001.jl \
    test/gold/layer2_tm/checks/check_owczarzy2008_tm.jl \
    test/gold/layer2_tm/checks/check_owczarzy2004_tm.jl \
    test/gold/layer2_tm/checks/check_bommarito2000_tm.jl \
    test/gold/layer3_structure/checks/check_archiveii_structure.jl \
    test/gold/layer3_structure/checks/check_archiveii_heavy.jl \
    test/gold/layer3_structure/checks/check_archiveii_extended.jl
do
    run_julia "$check"
done

echo "Pre-release validation passed."
