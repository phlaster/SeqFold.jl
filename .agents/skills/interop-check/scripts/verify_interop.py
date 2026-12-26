#!/usr/bin/env python3
"""Verify SeqFold.jl public syntax from Python via juliacall.

Covers scalar keyword string forms, MeltingConditions constructors, caches,
public non-exported helpers, batch functions, workspaces, `batch!`, and ntasks.
Run inside an environment with juliacall installed, e.g.:
  micromamba run -n sf-juliacall-verify python verify_interop.py [--repo PATH]
"""

import argparse
import importlib
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", default=None, help="path to the SeqFold.jl checkout (default: cwd)")
    args = ap.parse_args()
    repo = str(Path(args.repo or Path.cwd()).resolve())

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
        if isinstance(x, (str, bytes)):
            return x
        try:
            return [as_py(v) for v in x]
        except Exception:  # Julia objects may not be iterable
            return x

    def check(name, got, want):
        got = as_py(got)
        want = as_py(want)
        ok = got == want
        print(f"{'PASS' if ok else 'FAIL'}: {name}: got={got!r} want={want!r}")
        if not ok:
            failures.append(name)

    def check_true(name, got):
        ok = bool(got)
        print(f"{'PASS' if ok else 'FAIL'}: {name}: got={got!r}")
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

    # Scalar tm: one/two sequences, string conditions, keyword overrides
    check('tm("GGGGGG")', jl.tm("GGGGGG"), 12.3)
    check('tm("GGGGGG", conditions="std")', jl.tm("GGGGGG", conditions="std"), 2.6)
    check('tm("GGGGGG", conditions="std", Na=100)', jl.tm("GGGGGG", conditions="std", Na=100), 5.1)
    check('tm("ACCCCC", "GGGGGG")', jl.tm("ACCCCC", "GGGGGG"), 3.0)
    check('tm(:pcr via jl.Symbol)', jl.tm("GGGGGG", conditions=jl.Symbol("pcr")), 12.3)

    # MeltingConditions constructors
    check_true("MeltingConditions string", jl.seval('MeltingConditions("std") == MeltingConditions(:std)'))
    check("MeltingConditions positional", jl.SeqFold.get_tris(jl.MeltingConditions(10, 0, 0, 0, 10, 0, 0)), 10.0)
    check(
        "MeltingConditions keyword",
        jl.SeqFold.get_tris(jl.MeltingConditions(seq1_conc=10, seq2_conc=0, Na=0, K=0, Tris=10, Mg=0, dNTPs=0)),
        10.0,
    )
    check_true("MeltingConditions tuple", jl.seval('MeltingConditions((10, 0, 0, 0, 10, 0, 0)) isa MeltingConditions'))

    # fold / dg / dot_bracket and string molecule forms
    check('dg(..., molecule="dna")', jl.dg("GCGCGCGCGCG", molecule="dna"), -1.6)
    check('dg(..., molecule="rna")', jl.dg("GCGCGCGCGCG", molecule="rna"), -3.0)
    check('dg(..., molecule="auto")', jl.dg("GCGCGCGCGCG", molecule="auto"), -3.0)
    check('dg(..., molecule=jl.Symbol("dna"))', jl.dg("GCGCGCGCGCG", molecule=jl.Symbol("dna")), -1.6)
    check('dg(..., molecule="dna", salt=115)', jl.dg("GCGCGCGCGCG", molecule="dna", salt=115), -1.2)
    check('fold(..., salt=115) via dg', jl.dg(jl.fold("GCGCGCGCGCG", molecule="dna", salt=115)), jl.dg("GCGCGCGCGCG", molecule="dna", salt=115))
    check("dg(fold(seq))", jl.dg(jl.fold("ACGTACGTACGT", molecule="dna")), jl.dg("ACGTACGTACGT", molecule="dna"))
    check(
        'dot_bracket(fold(seq))',
        jl.dot_bracket(jl.fold("ACACGCAGCGGGTGTGGCTGTGGTGC")),
        jl.seval('dot_bracket(fold("ACACGCAGCGGGTGTGGCTGTGGTGC"))'),
    )
    check("fold returns FoldResult", jl.seval('fold("ACGTACGTACGT") isa SeqFold.FoldResult'), True)
    check("fold elements", jl.seval('SeqFold.get_elements(fold("ACGTACGTACGT"))[1] isa SeqFold.FoldElement'), True)
    check('tm(..., conditions="std", overhangs=True)', jl.tm("AAAGC", ".TTCG", conditions="std", overhangs=True), -52.6)
    check_true("tm_cache overhang full", jl.seval('SeqFold.tm_cache("AAAGC", ".TTCG"; conditions="std", overhangs=true)[1,end] == -52.6'))

    # Public non-exported helpers and caches (use SeqFold. prefix from Python)
    check("SeqFold.complement", jl.SeqFold.complement("ACGT"), "TGCA")
    check("SeqFold.revcomp", jl.SeqFold.revcomp("ACGT"), "ACGT")
    check("SeqFold.gc_content", jl.SeqFold.gc_content("ACGT"), 0.5)
    check_true('SeqFold.tm_cache size(4,4)', jl.seval('size(SeqFold.tm_cache("AAGC", "TTCG"; conditions="std")) == (4, 4)'))
    check_true('SeqFold.gc_cache size(4,4)', jl.seval('size(SeqFold.gc_cache("ACGT")) == (4, 4)'))
    check_true('SeqFold.dg_cache size(8,8)', jl.seval('size(SeqFold.dg_cache("ACGTACGT")) == (8, 8)'))

    # Errors
    check_raises('dg(..., molecule="protein")', lambda: jl.dg("GCGCGCGCGCG", molecule="protein"))
    check_raises('dg("ACGTACGTACGT", molecule="rna")', lambda: jl.dg("ACGTACGTACGT", molecule="rna"))
    check_raises('dg("ACGUACGUACGU", molecule="dna")', lambda: jl.dg("ACGUACGUACGU", molecule="dna"))
    check_raises('tm overhang internal gap', lambda: jl.tm("AAG.C", "TTCG", overhangs=True))
    check_raises('dg(..., salt=40)', lambda: jl.dg("GCGCGCGCGCG", molecule="dna", salt=40))
    check_raises('dg(..., salt=115) RNA', lambda: jl.dg("GCGCGCGCGCG", molecule="rna", salt=115))
    check_raises('MeltingConditions("foo")', lambda: jl.MeltingConditions("foo"))
    check_raises('tm_batch bad char', lambda: jl.tm_batch(["ACGTX"]))

    # Batch wrappers: Python lists, scalar string, pair form, kwargs, ntasks
    check("tm_batch list", jl.tm_batch(["GGGGGG", "ACGTACGT"]), [12.3, 20.5])
    check('tm_batch conditions="std"', jl.tm_batch(["GGGGGG"], conditions="std"), [2.6])
    check('tm_batch conditions="std", Na=100', jl.tm_batch(["GGGGGG"], conditions="std", Na=100), [5.1])
    check("tm_batch single", jl.tm_batch("GGGGGG"), [12.3])
    check("tm_batch pair", jl.tm_batch(["GGGGGG"], ["CCCCCC"]), [12.3])
    check("tm_batch ntasks string", jl.tm_batch(["GGGGGG", "ACGTACGT"], ntasks="all"), [12.3, 20.5])
    check("tm_batch ntasks int", jl.tm_batch(["GGGGGG"], ntasks=1), [12.3])
    check("dg_batch", jl.dg_batch(["GCGCGCGCGCG"], molecule="dna"), [-1.6])
    check("dg_batch single", jl.dg_batch("GCGCGCGCGCG", molecule="dna"), [-1.6])
    check("fold_batch len", len(jl.fold_batch(["ACGTACGTACGT"], molecule="dna")), 1)
    check('dg_batch salt=115', jl.dg_batch(["GCGCGCGCGCG"], molecule="dna", salt=115), [-1.2])
    check('fold_batch salt=115', jl.dg(jl.fold_batch(["GCGCGCGCGCG"], molecule="dna", salt=115)[0]),
          jl.dg("GCGCGCGCGCG", molecule="dna", salt=115))
    check('tm_batch overhangs pair', jl.tm_batch(["AAAGC"], [".TTCG"], conditions="std", overhangs=True), [-52.6])
    check_raises('tm_batch overhangs single', lambda: jl.tm_batch(["AAAGC"], overhangs=True))
    check_raises("tm_batch dimension mismatch", lambda: jl.tm_batch(["GGGGGG"], ["CCCCCC", "AAAAAA"]))

    # Workspace constructors and dispatch
    check_true("TmWorkspace keyword string", jl.seval('SeqFold.TmWorkspace(conditions="std") isa SeqFold.AbstractBatchWorkspace'))
    check_true("TmWorkspace positional string", jl.seval('SeqFold.TmWorkspace("std") isa SeqFold.TmWorkspace'))
    check_true("TmWorkspace override", jl.seval('SeqFold.get_na(SeqFold.get_conditions(SeqFold.TmWorkspace(conditions="std", Na=100))) == 100.0'))
    check_true("FoldWorkspace keyword", jl.seval('SeqFold.FoldWorkspace(temp=37.0, molecule="dna") isa SeqFold.AbstractBatchWorkspace'))
    check_true("FoldWorkspace positional", jl.seval('SeqFold.get_molecule(SeqFold.FoldWorkspace(37.0, "dna")) == :dna'))

    # Primary batch! from Python (public non-exported `batch!` needs getattr)
    out_tm = jl.Vector[jl.Float64]([0.0, 0.0])
    ws_tm = jl.SeqFold.TmWorkspace(conditions="pcr")
    check("batch! TmWorkspace", getattr(jl.SeqFold, "batch!")(out_tm, ws_tm, ["GGGGGG", "ACGTACGT"], ntasks="all"), [12.3, 20.5])
    check("batch! TmWorkspace single", getattr(jl.SeqFold, "batch!")(jl.Vector[jl.Float64]([0.0]), ws_tm, "GGGGGG"), [12.3])
    out_pair = jl.Vector[jl.Float64]([0.0])
    check("batch! TmWorkspace pair", getattr(jl.SeqFold, "batch!")(out_pair, ws_tm, ["GGGGGG"], ["CCCCCC"]), [12.3])
    out_dg = jl.Vector[jl.Float64]([0.0])
    ws_f = jl.SeqFold.FoldWorkspace(temp=37.0, molecule="dna")
    check("batch! FoldWorkspace dg", getattr(jl.SeqFold, "batch!")(out_dg, ws_f, ["GCGCGCGCGCG"]), [-1.6])
    check_true(
        "batch! FoldWorkspace fold",
        jl.seval('begin out=Vector{SeqFold.FoldResult}(undef, 1); SeqFold.batch!(out, SeqFold.FoldWorkspace(temp=37.0, molecule="dna"), ["ACGTACGTACGT"]); length(SeqFold.get_elements(out[end])) == 4 end'),
    )
    check_true("workspace show", jl.seval('occursin("TmWorkspace", sprint(show, SeqFold.TmWorkspace(conditions="pcr")))'))

    print("RESULT:", "ALL PASS" if not failures else f"FAILURES: {failures}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
