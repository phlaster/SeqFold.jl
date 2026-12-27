# Citations and references

SeqFold.jl grew out of the algorithmic ideas of the Python
[`seqfold`](https://github.com/Lattice-Automation/seqfold) library (MIT,
Copyright (c) 2019 Lattice Automation): it began as a Julia port of that
project and has since diverged. Its thermodynamic model and validation base
rely on published primary literature; the original MIT copyright notice is
preserved in `LICENSE`.
The NNDB parameter database is hosted at
[RNAstructure/NNDB](https://rna.urmc.rochester.edu/NNDB/).

## Thermodynamic parameters

- **Mathews, Disney, Childs, Schroeder, Zuker & Turner (2004)** — "Incorporating
  chemical modification constraints into a dynamic programming algorithm for
  prediction of RNA secondary structure." *Proceedings of the National Academy
  of Sciences* 101(19): 7287–7292.
  [doi:10.1073/pnas.0401799101](https://doi.org/10.1073/pnas.0401799101)
- **Mathews & Turner (2002)** — "Experimentally derived nearest neighbor
  parameters for the stability of RNA three- and four-way multibranch loops."
  *Biochemistry* 41(3): 869–880.
  [doi:10.1021/bi011441d](https://doi.org/10.1021/bi011441d)
- **Lu, Turner & Mathews (2006)** — "A set of nearest neighbor parameters for
  predicting the enthalpy change of RNA secondary structure formation."
  *Nucleic Acids Research* 34(18): 4912–4924.
  [doi:10.1093/nar/gkl472](https://doi.org/10.1093/nar/gkl472)
- **Mathews, Sabina, Zuker & Turner (1999)** — "Expanded sequence dependence of
  thermodynamic parameters provides improved prediction of RNA secondary
  structure." *Journal of Molecular Biology* 288(5): 911–940.
  [doi:10.1006/jmbi.1999.2700](https://doi.org/10.1006/jmbi.1999.2700)
- **SantaLucia Jr & Hicks (2004)** — "The thermodynamics of DNA structural
  motifs." *Annual Review of Biophysics and Biomolecular Structure* 33: 415–440.
  [doi:10.1146/annurev.biophys.32.110601.141800](https://doi.org/10.1146/annurev.biophys.32.110601.141800)
- **Turner & Mathews (2009)** — "NNDB: the nearest neighbor parameter database
  for predicting stability of nucleic acid secondary structure."
  *Nucleic Acids Research* 38(suppl_1): D280–D282.
  [doi:10.1093/nar/gkp892](https://doi.org/10.1093/nar/gkp892)

## Experimental melting-temperature data

- **Bommarito, Peyret & SantaLucia (2000)** — "Thermodynamic parameters for DNA
  sequences with dangling ends." *Nucleic Acids Research* 28(9): 1929–1934.
  [doi:10.1093/nar/28.9.1929](https://doi.org/10.1093/nar/28.9.1929)
- **Owczarzy, Vallone, Gallo, Paner, Lane & Benight (2004)** — "Effects of sodium
  ions on DNA duplex oligomers: improved predictions of melting temperatures."
  *Biochemistry* 43(12): 3537–3554.
  [doi:10.1021/bi034621r](https://doi.org/10.1021/bi034621r)
- **Owczarzy, Moreira, You, Behlke & Walder (2008)** — "Predicting stability of
  DNA duplexes in solutions containing magnesium and monovalent cations."
  *Biochemistry* 47(19): 5336–5353.
  [doi:10.1021/bi702363u](https://doi.org/10.1021/bi702363u)

## Algorithmic background

- **Nussinov & Jacobson (1980)** — "Fast algorithm for predicting the secondary
  structure of single-stranded RNA." *Proceedings of the National Academy of
  Sciences* 77(11): 6309–6313.
  [doi:10.1073/pnas.77.11.6309](https://doi.org/10.1073/pnas.77.11.6309)
- **Zuker & Stiegler (1981)** — "Optimal computer folding of large RNA sequences
  using thermodynamics and auxiliary information." *Nucleic Acids Research*
  9(1): 133–148.
  [doi:10.1093/nar/9.1.133](https://doi.org/10.1093/nar/9.1.133)
- **Jaeger, Turner & Zuker (1989)** — "Improved predictions of secondary
  structures for RNA." *Proceedings of the National Academy of Sciences*
  86(20): 7706–7710.
  [doi:10.1073/pnas.86.20.7706](https://doi.org/10.1073/pnas.86.20.7706)
- **Ward, Datta, Wise & Mathews (2017)** — "Advanced multi-loop algorithms for
  RNA secondary structure prediction reveal that the simplest model is best."
  *Nucleic Acids Research* 45(14): 8541–8550.
  [doi:10.1093/nar/gkx512](https://doi.org/10.1093/nar/gkx512)

## Structural benchmarks

- **Sloma & Mathews (2016)** — "Exact calculation of loop formation probability
  identifies folding motifs in RNA secondary structures." *RNA* 22(12):
  1808–1818. [doi:10.1261/rna.053694.115](https://doi.org/10.1261/rna.053694.115)
  Benchmark data via the
  [Q1Fold Zenodo record](https://doi.org/10.5281/zenodo.24330964).
