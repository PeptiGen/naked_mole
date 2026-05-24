# Reproducibility protocol for the NKM and ABP proteome-mining study

This protocol is written for a reviewer or student who wants to audit the study from the submitted files. It separates what can be reproduced offline from what was performed through external web servers.

## 1. Package structure

From the unpacked package root, the important files are:

- `manuscript_scientific_reports_NKM_ABP_final.docx` - main manuscript.
- `Supplementary_Information_scientific_reports_NKM_ABP_final.docx/.pdf` - supplementary tables and file map.
- `Supplementary_Data_1_source_tables_code/` - raw sources, processed tables, raw assay workbooks, synthesis COA/HPLC/MS PDFs and final figures.
- `Supplementary_Data_2_selection_funnels/` - numbered NKM and ABP selection funnels.
- `Supplementary_Code_1_rebuild_figures_and_tables.py` - rebuilds final figures from processed tables.
- `Supplementary_Code_2_validate_reproducibility.py` - validates the selection funnel and table consistency.
- `Supplementary_Code_3_reproducible_pipeline.ipynb` - notebook audit trail.
- `Supplementary_Code_4_rebuild_processed_assay_tables.py` - rebuilds assay summary tables from raw workbook result sheets.

## 2. Minimal offline validation

Run:

```bash
python3 Supplementary_Code_2_validate_reproducibility.py
```

Expected result:

```text
ALL CHECKS PASSED
```

This script checks expected stage counts, stage-to-stage containment, final NKM peptide matches in the local Naked Mole Rat Genome Resource-derived proteome, candidate/descriptor table agreement, concentration conversion to molar units and synthesis-document completeness.

## 3. Rebuild figures

Run:

```bash
python3 Supplementary_Code_1_rebuild_figures_and_tables.py
```

Expected result: a folder named `figures_final_rebuilt/` containing Figures 1-4 in PNG and TIF formats.

## 4. Rebuild processed assay summaries from raw workbook result sheets

Run:

```bash
python3 Supplementary_Code_4_rebuild_processed_assay_tables.py
```

Expected result: rebuilt assay CSV files in `processed_tables_rebuilt_from_raw/` and a message confirming that the rebuilt values match the submitted processed tables for the NKM/ABP peptides.

## 5. Route-specific workflow

### NKM route: cytotoxic/anticancer-prioritized mining

1. Start from `Supplementary_Data_1_source_tables_code/raw_sources/nkm_pipeline/naked_mole_rat_local_proteome_21436.fasta`. The NKM source proteome was obtained from the Naked Mole Rat Genome Resource downloads (http://www.naked-mole-rat.org/downloads/) and should be cited as: Keane, M. et al. The Naked Mole Rat Genome Resource: facilitating analyses of cancer and longevity-related adaptations. Bioinformatics 30, 3558-3560; https://doi.org/10.1093/bioinformatics/btu579 (2014).
2. Enumerate 8-21 aa peptide windows and rank by relativeScore. The archived length-stratified mining output is `NKM_01_top_1000_mined_peptides.csv`.
3. Retain iDACP anticancer-positive candidates: `NKM_02_iDACP_retained_310.csv`.
4. Retain ENNAACT/Timmons HARD probability >=0.99: `NKM_03_ENNAACT_Timmons_retained_176.csv`.
5. Retain ACPred-BMF probability =1: `NKM_04_ACPred_BMF_retained_45.csv`.
6. Remove predicted hemolytic sequences: `NKM_05_predicted_low_hemolysis_retained_24.csv`.
7. Apply cell-penetration, AMP, ProtParam and exact patent-sequence checks: `NKM_06_cell_penetration_AMP_ProtParam_shortlist_5.csv` and `NKM_07_synthesized_final_3.csv`.

### ABP route: antimicrobial-peptide mining followed by cytotoxicity testing

1. Start from `Supplementary_Data_1_source_tables_code/raw_sources/abp_pipeline/blautia_uniprot_UP000289794.fasta`.
2. Enumerate 8-15 aa peptide windows and rank by relativeScore: `ABP_01_top_1000_mined_peptides.csv`.
3. Retain relativeScore >0.85: `ABP_02_relativeScore_gt_0_85_retained_69.csv`.
4. Retain DBAASP linear AMP protocol 3 positives: `ABP_03_DBAASP_linear_AMP_protocol_3_retained_44.csv`.
5. Apply clustering and synthesis feasibility review: `ABP_04_DBAASP_clustering_final_6.csv` and `ABP_05_synthesized_final_6.csv`.

## 6. What is not fully reproducible offline

Some filters used public web servers. These servers cannot be frozen inside a supplementary zip file. For this reason, the package supplies the submitted inputs, archived outputs, thresholds and tool names. The reproducibility target is therefore: (i) audit the archived funnel, (ii) verify that each stage is contained in the previous stage, (iii) verify the numerical values used in the manuscript and figures, and (iv) provide enough information for a new investigator to rerun the same web-server steps manually.

## 7. Experimental reproducibility

The package includes raw workbooks for the cancer-cell viability and HEK293/HepG2 counter-screen assays, processed NKM/ABP-only CSV files and all synthesis COA/HPLC/MS PDFs. Exact experimental replication requires the cell lines, peptide synthesis and assay reagents described in the Methods section and in RU 2840111 C1.
