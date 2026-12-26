#!/usr/bin/env Rscript
# Verify SeqFold.jl public syntax from R via JuliaCall.
# Usage: Rscript verify_interop_r.R [path-to-SeqFold.jl]

args <- commandArgs(trailingOnly = TRUE)
repo <- if (length(args) >= 1) normalizePath(args[1]) else normalizePath(getwd())

library(JuliaCall)
julia_setup()

julia_eval(sprintf('using Pkg; Pkg.develop(PackageSpec(path="%s"))', repo))
julia_library("SeqFold")

failures <- character(0)
check_eq <- function(name, got, want) {
  got <- as.vector(got)
  want <- as.vector(want)
  ok <- isTRUE(all.equal(got, want))
  cat(sprintf("%s: %s: got=%s want=%s\n", if (ok) "PASS" else "FAIL", name,
              paste(got, collapse = ","), paste(want, collapse = ",")))
  if (!ok) failures <<- c(failures, name)
}
check_true <- function(name, got) check_eq(name, isTRUE(as.logical(got)), TRUE)
check_raises <- function(name, expr) {
  ok <- tryCatch({ force(expr); FALSE }, error = function(e) TRUE)
  cat(sprintf("%s: %s\n", if (ok) "PASS" else "FAIL", name))
  if (!ok) failures <<- c(failures, name)
}

# Scalar tm: one/two sequences, string conditions, keyword overrides, Symbol
check_eq("tm default", julia_call("tm", "GGGGGG"), 12.3)
check_eq("tm std string", julia_call("tm", "GGGGGG", conditions = "std"), 2.6)
check_eq("tm std Na", julia_call("tm", "GGGGGG", conditions = "std", Na = 100), 5.1)
check_eq("tm pair", julia_call("tm", "ACCCCC", "GGGGGG"), 3.0)
check_eq("tm Symbol conditions", julia_eval('tm("GGGGGG"; conditions=:pcr)'), 12.3)

# MeltingConditions constructors
check_true("MeltingConditions string", julia_eval('MeltingConditions("std") == MeltingConditions(:std)'))
check_eq("MeltingConditions positional", julia_call("MeltingConditions", 10, 0, 0, 0, 10, 0, 0)$Tris, 10.0)
check_eq("MeltingConditions keyword",
         julia_call("MeltingConditions", seq1_conc = 10, seq2_conc = 0, Na = 0,
                    K = 0, Tris = 10, Mg = 0, dNTPs = 0)$Tris, 10.0)
check_true("MeltingConditions tuple", julia_eval('MeltingConditions((10, 0, 0, 0, 10, 0, 0)) isa MeltingConditions'))

# fold / dg / dot_bracket and string molecule forms
check_eq("dg dna string", julia_call("dg", "GCGCGCGCGCG", molecule = "dna"), -1.6)
check_eq("dg rna string", julia_call("dg", "GCGCGCGCGCG", molecule = "rna"), -3.0)
check_eq("dg auto string", julia_call("dg", "GCGCGCGCGCG", molecule = "auto"), -3.0)
check_eq("dg Symbol dna", julia_eval('dg("GCGCGCGCGCG"; molecule=:dna)'), -1.6)
check_eq("dg salt numeric", julia_call("dg", "GCGCGCGCGCG", molecule = "dna", salt = 115), -1.2)
check_eq("fold salt via dg", julia_call("dg", julia_call("fold", "GCGCGCGCGCG", molecule = "dna", salt = 115)),
         julia_call("dg", "GCGCGCGCGCG", molecule = "dna", salt = 115))
check_eq("dg(fold(seq))", julia_call("dg", julia_call("fold", "ACGTACGTACGT", molecule = "dna")),
         julia_call("dg", "ACGTACGTACGT", molecule = "dna"))
check_eq("dot_bracket(fold(seq))",
         julia_call("dot_bracket", julia_call("fold", "ACACGCAGCGGGTGTGGCTGTGGTGC")),
         julia_eval('dot_bracket(fold("ACACGCAGCGGGTGTGGCTGTGGTGC"))'))
check_true("fold returns FoldResult", julia_eval('fold("ACGTACGTACGT") isa SeqFold.FoldResult'))
check_true("fold elements", julia_eval('SeqFold.get_elements(fold("ACGTACGTACGT"))[1] isa SeqFold.FoldElement'))
check_eq("tm overhangs", julia_call("tm", "AAAGC", ".TTCG", conditions = "std", overhangs = TRUE), -52.6)
check_true("tm_cache overhang full", julia_eval('SeqFold.tm_cache("AAAGC", ".TTCG"; conditions="std", overhangs=true)[1,end] == -52.6'))

# Public non-exported helpers and caches (SeqFold. prefix)
check_eq("SeqFold.complement", julia_call("SeqFold.complement", "ACGT"), "TGCA")
check_eq("SeqFold.revcomp", julia_call("SeqFold.revcomp", "ACGT"), "ACGT")
check_eq("SeqFold.gc_content", julia_call("SeqFold.gc_content", "ACGT"), 0.5)
check_true("SeqFold.tm_cache size", julia_eval('size(SeqFold.tm_cache("AAGC", "TTCG"; conditions="std")) == (4, 4)'))
check_true("SeqFold.gc_cache size", julia_eval('size(SeqFold.gc_cache("ACGT")) == (4, 4)'))
check_true("SeqFold.dg_cache size", julia_eval('size(SeqFold.dg_cache("ACGTACGT")) == (8, 8)'))

# Errors
check_raises("dg protein error", julia_call("dg", "GCGCGCGCGCG", molecule = "protein"))
check_raises("dg rna on T error", julia_call("dg", "ACGTACGTACGT", molecule = "rna"))
check_raises("dg dna on U error", julia_call("dg", "ACGUACGUACGU", molecule = "dna"))
check_raises("tm overhang internal gap", julia_call("tm", "AAG.C", "TTCG", overhangs = TRUE))
check_raises("dg salt range error", julia_call("dg", "GCGCGCGCGCG", molecule = "dna", salt = 40))
check_raises("dg salt RNA error", julia_call("dg", "GCGCGCGCGCG", molecule = "rna", salt = 115))
check_raises("MeltingConditions bad string", julia_call("MeltingConditions", "foo"))
check_raises("tm_batch bad char", julia_call("tm_batch", "ACGTX"))

# Batch wrappers: R vectors, scalar strings (length-1 vectors), pair form, ntasks
check_eq("tm_batch", julia_call("tm_batch", c("GGGGGG", "ACGTACGT")), c(12.3, 20.5))
check_eq("tm_batch std", julia_call("tm_batch", c("GGGGGG"), conditions = "std"), c(2.6))
check_eq("tm_batch std Na", julia_call("tm_batch", c("GGGGGG"), conditions = "std", Na = 100), c(5.1))
check_eq("tm_batch single", julia_call("tm_batch", "GGGGGG"), c(12.3))
check_eq("tm_batch pair", julia_call("tm_batch", c("GGGGGG"), c("CCCCCC")), c(12.3))
check_eq("tm_batch ntasks all", julia_call("tm_batch", c("GGGGGG", "ACGTACGT"), ntasks = "all"), c(12.3, 20.5))
check_eq("tm_batch ntasks int", julia_call("tm_batch", c("GGGGGG"), ntasks = 1), c(12.3))
check_eq("dg_batch", julia_call("dg_batch", c("GCGCGCGCGCG"), molecule = "dna"), c(-1.6))
check_eq("dg_batch single", julia_call("dg_batch", "GCGCGCGCGCG", molecule = "dna"), c(-1.6))
check_eq("fold_batch len", length(julia_call("fold_batch", c("ACGTACGTACGT"), molecule = "dna")), 1)
check_eq("dg_batch salt", julia_call("dg_batch", c("GCGCGCGCGCG"), molecule = "dna", salt = 115), c(-1.2))
check_eq("tm_batch overhangs pair", julia_call("tm_batch", c("AAAGC"), c(".TTCG"), conditions = "std", overhangs = TRUE), c(-52.6))
check_raises("tm_batch overhangs single", julia_call("tm_batch", c("AAAGC"), overhangs = TRUE))
check_raises("tm_batch dimension mismatch", julia_call("tm_batch", c("GGGGGG"), c("CCCCCC", "AAAAAA")))

# Workspace constructors and dispatch
check_true("TmWorkspace keyword string", julia_eval('SeqFold.TmWorkspace(conditions="std") isa SeqFold.AbstractBatchWorkspace'))
check_true("TmWorkspace positional string", julia_eval('SeqFold.TmWorkspace("std") isa SeqFold.TmWorkspace'))
check_true("TmWorkspace override", julia_eval('SeqFold.get_na(SeqFold.get_conditions(SeqFold.TmWorkspace(conditions="std", Na=100))) == 100.0'))
check_true("FoldWorkspace keyword", julia_eval('SeqFold.FoldWorkspace(temp=37.0, molecule="dna") isa SeqFold.AbstractBatchWorkspace'))
check_true("FoldWorkspace positional", julia_eval('SeqFold.get_molecule(SeqFold.FoldWorkspace(37.0, "dna")) == :dna'))

# Primary batch! from R
ws_tm <- julia_eval('SeqFold.TmWorkspace(conditions="pcr")')
out_tm <- julia_eval('Vector{Float64}(undef, 2)')
check_eq("batch! TmWorkspace", julia_call("SeqFold.batch!", out_tm, ws_tm, c("GGGGGG", "ACGTACGT"), ntasks = "all"), c(12.3, 20.5))
check_eq("batch! TmWorkspace single",
         julia_eval('begin out=Vector{Float64}(undef,1); SeqFold.batch!(out, SeqFold.TmWorkspace(conditions="pcr"), "GGGGGG"); out end'), 12.3)
check_eq("batch! TmWorkspace pair",
         julia_eval('begin out=Vector{Float64}(undef,1); ws=SeqFold.TmWorkspace(conditions="pcr"); SeqFold.batch!(out, ws, ["GGGGGG"], ["CCCCCC"]); out end'), 12.3)
ws_f <- julia_call("SeqFold.FoldWorkspace", temp=37.0, molecule="dna")
out_dg <- julia_eval('Vector{Float64}(undef, 2)')
check_eq("batch! FoldWorkspace dg",
         julia_call("SeqFold.batch!", out_dg, ws_f, c("GCGCGCGCGCG", "ACGTACGT")), c(-1.6, 2.0))
check_true("batch! FoldWorkspace fold",
           julia_eval('begin out=Vector{SeqFold.FoldResult}(undef, 1); SeqFold.batch!(out, SeqFold.FoldWorkspace(temp=37.0, molecule="dna"), ["ACGTACGTACGT"]); length(SeqFold.get_elements(out[end])) == 4 end'))
check_true("workspace show", julia_eval('occursin("TmWorkspace", sprint(show, SeqFold.TmWorkspace(conditions="pcr")))'))

if (length(failures) == 0) {
  cat("RESULT: ALL PASS\n")
} else {
  cat("RESULT: FAILURES:", paste(failures, collapse = ", "), "\n")
  quit(status = 1)
}
