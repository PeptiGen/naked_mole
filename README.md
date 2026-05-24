# NKM/ABP proteome-mined cytotoxic peptide workflow

This repository is the public-code/data companion for the manuscript:

**Proteome mining identifies short cytotoxic peptide candidates from naked mole-rat and Blautia producta proteomes**

It contains the source-traceable NKM and ABP selection funnels, processed assay tables, raw workbook sources, synthesis COA/HPLC/MS PDFs, final figure generation code and validation scripts.

Public repository: https://github.com/PeptiGen/naked_mole

## Authors

Albert Bolatchiev, Vladimir Baturin, Nikolai Didenko, Elizaveta Shchetinina and Evgeny Shchetinin. Correspondence: Albert Bolatchiev, bolatalbert@gmail.com.

## Source proteomes

- NKM route: local naked mole-rat proteome FASTA with 21,436 protein entries, obtained from the Naked Mole Rat Genome Resource downloads (http://www.naked-mole-rat.org/downloads/). Cite: Keane, M. et al. The Naked Mole Rat Genome Resource: facilitating analyses of cancer and longevity-related adaptations. Bioinformatics 30, 3558-3560; https://doi.org/10.1093/bioinformatics/btu579 (2014).
- ABP route: *Blautia producta* UniProt proteome UP000289794 with 5,475 proteins.

## Quick validation

```bash
python3 -m pip install -r requirements.txt
python3 Supplementary_Code_2_validate_reproducibility.py
python3 Supplementary_Code_4_rebuild_processed_assay_tables.py
python3 Supplementary_Code_1_rebuild_figures_and_tables.py
```

Expected validation messages:

- `ALL CHECKS PASSED`
- `RAW ASSAY WORKBOOK REBUILD PASSED`

The figure script writes rebuilt figures to `figures_final_rebuilt/`. The notebook `Supplementary_Code_3_reproducible_pipeline.ipynb` provides an interactive audit trail.

## Repository link for manuscript

Use https://github.com/PeptiGen/naked_mole in the manuscript Data availability and Code availability sections. For journal-grade permanence, create a tagged release and archive it in Zenodo, Figshare or OSF, then add the DOI/accession if requested by the journal.
