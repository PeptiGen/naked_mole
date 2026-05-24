#!/usr/bin/env python3
"""Rebuild NKM/ABP-only assay summary tables from archived raw workbook result sheets.

The script reads the Russian-language worksheet named 'результаты' in the archived Excel
workbooks. It uses the already finalized candidate table for peptide molecular weights and
filters to the nine NKM/ABP peptides used in the manuscript.
"""
from __future__ import annotations
from pathlib import Path
import re, math
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA1 = ROOT / "Supplementary_Data_1_source_tables_code"
if not DATA1.exists():
    DATA1 = ROOT
PROC = DATA1 / "processed_tables"
RAW = DATA1 / "raw_sources"
OUT = ROOT / "processed_tables_rebuilt_from_raw"
OUT.mkdir(exist_ok=True)

cand = pd.read_csv(PROC / "candidate_table_NKM_ABP_only.csv")
peptides = set(cand.peptide)
mw = cand.set_index("peptide").mw_g_mol.to_dict()

def parse_results_sheet(path: Path, label: str, kind: str) -> pd.DataFrame:
    df = pd.read_excel(path, sheet_name="результаты", header=None)
    rows = []
    current_conc = None
    for _, r in df.iterrows():
        first = r.iloc[0]
        if isinstance(first, str) and "мкг/мл" in first:
            m = re.search(r"(\d+)", first)
            current_conc = int(m.group(1)) if m else None
            continue
        if current_conc is None or not isinstance(first, str):
            continue
        peptide = first.strip()
        if peptide not in peptides:
            continue
        mean = float(r.iloc[1])
        sem = float(r.iloc[2])
        tstat = float(r.iloc[3]) if pd.notna(r.iloc[3]) else float('nan')
        rows.append({
            ("cell_line" if kind == "cancer" else "cell_model"): label,
            "compound": peptide,
            "concentration_ug_ml": current_conc,
            "mean_viability_fraction": mean,
            "sem_fraction": sem,
            "t_statistic": tstat,
            "source_file": f"rebuilt from {path.name}",
            "mw_g_mol": mw[peptide],
            "concentration_uM": current_conc * 1000.0 / mw[peptide],
        })
    return pd.DataFrame(rows)

cancer_files = {
    "A549": RAW / "cancer_assays" / "a549.xlsx",
    "ASPC-1": RAW / "cancer_assays" / "aspc-1.xlsx",
    "SK-MEL-2": RAW / "cancer_assays" / "sk-mel-2.xlsx",
}
rebuilt_cancer = pd.concat([parse_results_sheet(p, label, "cancer") for label, p in cancer_files.items()], ignore_index=True)
rebuilt_cancer = rebuilt_cancer.sort_values(["cell_line", "concentration_ug_ml", "compound"]).reset_index(drop=True)
rebuilt_cancer.to_csv(OUT / "cancer_viability_NKM_ABP_only_rebuilt_from_raw.csv", index=False)

counter_files = {
    "HEK293 kidney": RAW / "counter_screen" / "kidney_HEK293.xlsx",
    "HepG2 liver": RAW / "counter_screen" / "liver_HepG2.xlsx",
}
rebuilt_counter = pd.concat([parse_results_sheet(p, label, "counter") for label, p in counter_files.items()], ignore_index=True)
rebuilt_counter = rebuilt_counter[rebuilt_counter.compound.isin({"NKM9", "ABP40"})].sort_values(["cell_model", "concentration_ug_ml", "compound"]).reset_index(drop=True)
rebuilt_counter.to_csv(OUT / "kidney_liver_counter_screen_NKM_ABP_only_rebuilt_from_raw.csv", index=False)

def compare_with_processed(rebuilt: pd.DataFrame, processed_path: Path, keys: list[str]) -> None:
    processed = pd.read_csv(processed_path).sort_values(keys).reset_index(drop=True)
    rebuilt = rebuilt.sort_values(keys).reset_index(drop=True)
    if len(rebuilt) != len(processed):
        raise AssertionError(f"Row count mismatch for {processed_path.name}: rebuilt {len(rebuilt)}, processed {len(processed)}")
    for col in ["mean_viability_fraction", "sem_fraction", "concentration_uM"]:
        for i, (a, b) in enumerate(zip(rebuilt[col], processed[col])):
            if not math.isclose(float(a), float(b), rel_tol=1e-7, abs_tol=1e-7):
                raise AssertionError(f"Mismatch in {processed_path.name}, column {col}, row {i}: {a} vs {b}")

compare_with_processed(rebuilt_cancer, PROC / "cancer_viability_NKM_ABP_only.csv", ["cell_line", "concentration_ug_ml", "compound"])
compare_with_processed(rebuilt_counter, PROC / "kidney_liver_counter_screen_NKM_ABP_only.csv", ["cell_model", "concentration_ug_ml", "compound"])
print("RAW ASSAY WORKBOOK REBUILD PASSED")
print(f"Rebuilt tables written to {OUT}")
