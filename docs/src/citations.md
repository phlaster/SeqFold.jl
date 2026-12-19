# Citations and references

`SeqFold.jl` grew out of the algorithmic ideas of the Python
[`seqfold`](https://github.com/Lattice-Automation/seqfold) library. Its
thermodynamic model and validation base rely on published primary literature.
The NNDB parameter database is hosted at
[RNAstructure/NNDB](https://rna.urmc.rochester.edu/NNDB/), and the original
Python implementation is at
[Lattice-Automation/seqfold](https://github.com/Lattice-Automation/seqfold).

## Thermodynamic parameters and validation

* **Mathews et al. (2004):**
  > Mathews, D. H., Disney, M. D., Childs, J. L., Schroeder, S. J., Zuker, M., & Turner, D. H. (2004). Incorporating chemical modification constraints into a dynamic programming algorithm for prediction of RNA secondary structure. *Proceedings of the National Academy of Sciences*, 101(19), 7287–7292.
* **Mathews & Turner (2002):**
  > Mathews, D. H., & Turner, D. H. (2002). Experimentally derived nearest neighbor parameters for the stability of RNA three- and four-way multibranch loops. *Biochemistry*, 41(3), 869–880.
* **Lu et al. (2006):**
  > Lu, Z. J., Turner, D. H., & Mathews, D. H. (2006). A set of nearest neighbor parameters for predicting the enthalpy change of RNA secondary structure formation. *Nucleic Acids Research*, 34(18), 4912–4924.
* **Mathews et al. (1999):**
  > Mathews, D. H., Sabina, J., Zuker, M., & Turner, D. H. (1999). Expanded sequence dependence of thermodynamic parameters provides improved prediction of RNA secondary structure. *Journal of Molecular Biology*, 288(5), 911–940.
* **SantaLucia & Hicks (2004):**
  > SantaLucia Jr, J., & Hicks, D. (2004). The thermodynamics of DNA structural motifs. *Annual Review of Biophysics and Biomolecular Structure*, 33, 415–440.
* **Owczarzy et al. (2004, 2008):**
  > Owczarzy, R., Vallone, P. M., Gallo, F. J., Paner, T. M., Lane, M. J., & Benight, A. S. (2004). Effects of sodium ions on DNA duplex oligomers: improved predictions of melting temperatures. *Biochemistry*, 43(12), 3537–3554.
  >
  > Owczarzy, R., Moreira, B. G., You, Y., Behlke, M. A., & Walder, J. A. (2008). Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations. *Biochemistry*, 47(19), 5336–5353.
* **Sloma & Mathews (2016):**
  > Sloma, M. F., & Mathews, D. H. (2016). Exact calculation of loop formation probability identifies folding motifs in RNA secondary structures. *RNA*, 22(12), 1808–1818.
* **NNDB (Turner 2004):**
  > Turner, D. H., & Mathews, D. H. (2009). NNDB: the nearest neighbor parameter database for predicting stability of nucleic acid secondary structure. *Nucleic Acids Research*, 38(suppl_1), D280–D282.

## Algorithmic background

* **Nussinov & Jacobson (1980):**
  > Nussinov, R., & Jacobson, A. B. (1980). Fast algorithm for predicting the secondary structure of single-stranded RNA. *Proceedings of the National Academy of Sciences*, 77(11), 6309–6313.
* **Zuker & Stiegler (1981):**
  > Zuker, M., & Stiegler, P. (1981). Optimal computer folding of large RNA sequences using thermodynamics and auxiliary information. *Nucleic Acids Research*, 9(1), 133–148.
* **Jaeger et al. (1989):**
  > Jaeger, J. A., Turner, D. H., & Zuker, M. (1989). Improved predictions of secondary structures for RNA. *Proceedings of the National Academy of Sciences*, 86(20), 7706–7710.
* **Ward et al. (2017):**
  > Ward, M., Datta, A., Wise, M., & Mathews, D. H. (2017). Advanced multi-loop algorithms for RNA secondary structure prediction reveal that the simplest model is best. *Nucleic Acids Research*, 45(14), 8541–8550.
