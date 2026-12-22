#!/usr/bin/env Rscript
# Verify SeqFold.jl scalar and batch string/symbol keyword forms from R via JuliaCall.
# Usage: Rscript verify_interop_r.R [path-to-SeqFold.jl]

args <- commandArgs(trailingOnly = TRUE)
repo <- if (length(args) >= 1) normalizePath(args[1]) else normalizePath(getwd())

library(JuliaCall)
julia_setup()

julia_eval(sprintf('using Pkg; Pkg.develop(PackageSpec(path="%s"))', repo))
julia_library("SeqFold")

failures <- character(0)
check_eq <- function(name, got, want) {
  ok <- isTRUE(all.equal(as.vector(got), as.vector(want)))
  cat(sprintf("%s: %s: got=%s want=%s\n", if (ok) "PASS" else "FAIL", name,
              paste(got, collapse = ","), paste(want, collapse = ",")))
  if (!ok) failures <<- c(failures, name)
}
check_raises <- function(name, expr) {
  ok <- tryCatch({ force(expr); FALSE }, error = function(e) TRUE)
  cat(sprintf("%s: %s\n", if (ok) "PASS" else "FAIL", name))
  if (!ok) failures <<- c(failures, name)
}

# Scalar string/symbol keyword forms
check_eq("tm default", julia_call("tm", "GGGGGG"), 12.3)
check_eq("tm std string", julia_call("tm", "GGGGGG", conditions = "std"), 2.6)
check_eq("tm std Na", julia_call("tm", "GGGGGG", conditions = "std", Na = 100), 5.1)
check_eq("dg dna string", julia_call("dg", "GCGCGCGCGCG", molecule = "dna"), -1.6)
check_eq("dg rna string", julia_call("dg", "GCGCGCGCGCG", molecule = "rna"), -3.0)
check_eq("MeltingConditions string", julia_eval('MeltingConditions("std") == MeltingConditions(:std)'), TRUE)
check_raises("dg protein error", julia_call("dg", "GCGCGCGCGCG", molecule = "protein"))
check_raises("dg rna on T error", julia_call("dg", "ACGTACGTACGT", molecule = "rna"))

# Batch API, including R length-1 vectors (which arrive as a single String)
check_eq("tm_batch", julia_call("tm_batch", c("GGGGGG", "ACGTACGT")), c(12.3, 20.5))
check_eq("tm_batch single", julia_call("tm_batch", "GGGGGG"), 12.3)
check_eq("tm_batch pair", julia_call("tm_batch", c("GGGGGG"), c("CCCCCC")), 12.3)
check_eq("dg_batch", julia_call("dg_batch", c("GCGCGCGCGCG"), molecule = "dna"), -1.6)
check_eq("dg_batch single", julia_call("dg_batch", "GCGCGCGCGCG", molecule = "dna"), -1.6)
check_eq("fold_batch len", length(julia_call("fold_batch", c("ACGTACGTACGT"), molecule = "dna")), 1)
check_eq("ntasks all", julia_call("tm_batch", c("GGGGGG", "ACGTACGT"), ntasks = "all"), c(12.3, 20.5))
check_eq("workspace batch!", julia_eval('begin ws=SeqFold.TmWorkspace(conditions=:pcr); out=Vector{Float64}(undef,2); SeqFold.batch!(out, ws, ["GGGGGG","ACGTACGT"]); out end'), c(12.3, 20.5))

if (length(failures) == 0) {
  cat("RESULT: ALL PASS\n")
} else {
  cat("RESULT: FAILURES:", paste(failures, collapse = ", "), "\n")
  quit(status = 1)
}
