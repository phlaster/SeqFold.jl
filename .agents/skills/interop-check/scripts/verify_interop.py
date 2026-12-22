#!/usr/bin/env python3
"""Verify SeqFold.jl string/symbol keyword forms from Python via juliacall.

Run inside an environment with juliacall installed, e.g.:
  micromamba run -n sf-juliacall-verify python verify_interop.py [--repo PATH]
"""

import argparse
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", default=None, help="path to the SeqFold.jl checkout (default: cwd)")
    args = ap.parse_args()
    repo = str(Path(args.repo or Path.cwd()).resolve())

    import importlib

    try:
        jl = importlib.import_module("juliacall").Main
    except ImportError as exc:
        raise SystemExit(
            "juliacall is not installed in this Python; run inside the micromamba "
            "environment described in SKILL.md"
        ) from exc

    jl.seval(f'using Pkg; Pkg.develop(PackageSpec(path="{repo}"))')
    jl.seval("using SeqFold")

    failures = []

    def as_py(x):
        try:
            return [as_py(v) for v in x]
        except TypeError:
            return x

    def check(name, got, want):
        got = as_py(got)
        want = as_py(want)
        ok = got == want
        print(f"{'PASS' if ok else 'FAIL'}: {name}: got={got!r} want={want!r}")
        if not ok:
            failures.append(name)

    def check_raises(name, fn):
        try:
            fn()
        except Exception as exc:  # noqa: BLE001 - print and continue checks
            print(f"PASS: {name}: raised {type(exc).__name__}")
            return
        print(f"FAIL: {name}: no exception raised")
        failures.append(name)

    # fold/dg molecule keyword: String form, Symbol back-compat, default auto
    check('dg(..., molecule="dna")', jl.dg("GCGCGCGCGCG", molecule="dna"), -1.6)
    check('dg(..., molecule="rna")', jl.dg("GCGCGCGCGCG", molecule="rna"), -3.0)
    check('dg(..., molecule="auto")', jl.dg("GCGCGCGCGCG", molecule="auto"), -3.0)
    check('dg(..., molecule=jl.Symbol("dna"))', jl.dg("GCGCGCGCGCG", molecule=jl.Symbol("dna")), -1.6)
    check(
        'dg("ACGTACGTACGT") default auto',
        jl.dg("ACGTACGTACGT"),
        jl.dg("ACGTACGTACGT", molecule="dna"),
    )
    check(
        'fold(..., molecule="dna") count',
        len(jl.fold("GCGCGCGCGCG", molecule="dna")),
        len(jl.fold("GCGCGCGCGCG", molecule=jl.Symbol("dna"))),
    )
    check_raises('dg(..., molecule="protein")', lambda: jl.dg("GCGCGCGCGCG", molecule="protein"))
    check_raises('dg("ACGTACGTACGT", molecule="rna")', lambda: jl.dg("ACGTACGTACGT", molecule="rna"))
    check_raises('dg("ACGUACGUACGU", molecule="dna")', lambda: jl.dg("ACGUACGUACGU", molecule="dna"))

    # tm conditions keyword: String form, overrides, MeltingConditions string form
    check('tm("GGGGGG", conditions="std")', jl.tm("GGGGGG", conditions="std"), 2.6)
    check('tm("GGGGGG", conditions="pcr")', jl.tm("GGGGGG", conditions="pcr"), 12.3)
    check('tm("GGGGGG", conditions="std", Na=100)', jl.tm("GGGGGG", conditions="std", Na=100), 5.1)
    check(
        'MeltingConditions("std") == MeltingConditions(:std)',
        jl.seval('MeltingConditions("std") == MeltingConditions(:std)'),
        True,
    )
    check(
        'MeltingConditions("pcr") == MeltingConditions(:pcr)',
        jl.seval('MeltingConditions("pcr") == MeltingConditions(:pcr)'),
        True,
    )
    check_raises('MeltingConditions("foo")', lambda: jl.seval('MeltingConditions("foo")'))

    # batch API: Python lists, scalar string, pair form, workspace, ntasks strings
    check('tm_batch', jl.tm_batch(["GGGGGG", "ACGTACGT"]), [12.3, 20.5])
    check('tm_batch single', jl.tm_batch("GGGGGG"), [12.3])
    check('tm_batch pair', jl.tm_batch(["GGGGGG"], ["CCCCCC"]), [12.3])
    check('dg_batch', jl.dg_batch(["GCGCGCGCGCG"], molecule="dna"), [-1.6])
    check('fold_batch len', len(jl.fold_batch(["ACGTACGTACGT"], molecule="dna")), 1)
    check('ntasks all', jl.tm_batch(["GGGGGG", "ACGTACGT"], ntasks="all"), [12.3, 20.5])
    check(
        'workspace batch!',
        jl.seval('begin ws=SeqFold.TmWorkspace(conditions=:pcr); out=Vector{Float64}(undef,2); SeqFold.batch!(out, ws, ["GGGGGG","ACGTACGT"]); out end'),
        [12.3, 20.5],
    )

    print("RESULT:", "ALL PASS" if not failures else f"FAILURES: {failures}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
