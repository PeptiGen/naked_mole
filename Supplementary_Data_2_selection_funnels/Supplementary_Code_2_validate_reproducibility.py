#!/usr/bin/env python3
"""Validate archived NKM/ABP selection funnels and processed tables."""
from __future__ import annotations
import csv, math, re, zipfile, tempfile, shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def ensure_dir(name: str) -> Path:
    direct = ROOT / name
    if direct.exists():
        return direct
    zipped = ROOT / f"{name}.zip"
    if zipped.exists():
        tmp = ROOT / f"_{name}_unzipped_for_validation"
        if tmp.exists(): shutil.rmtree(tmp)
        tmp.mkdir()
        with zipfile.ZipFile(zipped) as z:
            z.extractall(tmp)
        candidate = tmp / name
        return candidate if candidate.exists() else tmp
    raise FileNotFoundError(f"Cannot find {name} or {name}.zip in {ROOT}")

DATA1 = ensure_dir("Supplementary_Data_1_source_tables_code")
DATA2 = ensure_dir("Supplementary_Data_2_selection_funnels")
# Some zips contain the folder itself; normalize if needed.
if (DATA2 / "Supplementary_Data_2_selection_funnels").exists():
    DATA2 = DATA2 / "Supplementary_Data_2_selection_funnels"
PROC = DATA1 / "processed_tables"

def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))

def seqs(path: Path) -> set[str]:
    rows = read_csv(path)
    key = "sequence" if rows and "sequence" in rows[0] else "Seq"
    return {row[key].strip() for row in rows if row.get(key, "").strip()}

def assert_true(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)

checks: list[str] = []
expected_counts = {
    "NKM_naked_mole_rat_selection_funnel/NKM_01_top_1000_mined_peptides.csv": 1000,
    "NKM_naked_mole_rat_selection_funnel/NKM_02_iDACP_retained_310.csv": 310,
    "NKM_naked_mole_rat_selection_funnel/NKM_03_ENNAACT_Timmons_retained_176.csv": 176,
    "NKM_naked_mole_rat_selection_funnel/NKM_04_ACPred_BMF_retained_45.csv": 45,
    "NKM_naked_mole_rat_selection_funnel/NKM_05_predicted_low_hemolysis_retained_24.csv": 24,
    "NKM_naked_mole_rat_selection_funnel/NKM_06_cell_penetration_AMP_ProtParam_shortlist_5.csv": 5,
    "NKM_naked_mole_rat_selection_funnel/NKM_07_synthesized_final_3.csv": 3,
    "ABP_Blautia_producta_selection_funnel/ABP_01_top_1000_mined_peptides.csv": 1000,
    "ABP_Blautia_producta_selection_funnel/ABP_02_relativeScore_gt_0_85_retained_69.csv": 69,
    "ABP_Blautia_producta_selection_funnel/ABP_03_DBAASP_linear_AMP_protocol_3_retained_44.csv": 44,
    "ABP_Blautia_producta_selection_funnel/ABP_04_DBAASP_clustering_final_6.csv": 6,
    "ABP_Blautia_producta_selection_funnel/ABP_05_synthesized_final_6.csv": 6,
}
for rel, expected in expected_counts.items():
    observed = len(read_csv(DATA2 / rel))
    assert_true(observed == expected, f"{rel}: expected {expected}, observed {observed}")
    checks.append(f"count {rel} = {observed}")

chains = [
    ["NKM_naked_mole_rat_selection_funnel/NKM_01_top_1000_mined_peptides.csv",
     "NKM_naked_mole_rat_selection_funnel/NKM_02_iDACP_retained_310.csv",
     "NKM_naked_mole_rat_selection_funnel/NKM_03_ENNAACT_Timmons_retained_176.csv",
     "NKM_naked_mole_rat_selection_funnel/NKM_04_ACPred_BMF_retained_45.csv",
     "NKM_naked_mole_rat_selection_funnel/NKM_05_predicted_low_hemolysis_retained_24.csv",
     "NKM_naked_mole_rat_selection_funnel/NKM_06_cell_penetration_AMP_ProtParam_shortlist_5.csv",
     "NKM_naked_mole_rat_selection_funnel/NKM_07_synthesized_final_3.csv"],
    ["ABP_Blautia_producta_selection_funnel/ABP_01_top_1000_mined_peptides.csv",
     "ABP_Blautia_producta_selection_funnel/ABP_02_relativeScore_gt_0_85_retained_69.csv",
     "ABP_Blautia_producta_selection_funnel/ABP_03_DBAASP_linear_AMP_protocol_3_retained_44.csv",
     "ABP_Blautia_producta_selection_funnel/ABP_04_DBAASP_clustering_final_6.csv",
     "ABP_Blautia_producta_selection_funnel/ABP_05_synthesized_final_6.csv"],
]
for chain in chains:
    for previous, current in zip(chain, chain[1:]):
        missing = seqs(DATA2 / current) - seqs(DATA2 / previous)
        assert_true(not missing, f"{current} contains sequences absent from {previous}: {sorted(missing)[:5]}")
        checks.append(f"subset {current} <= {previous}")

matches = read_csv(DATA2 / "NKM_naked_mole_rat_selection_funnel/NKM_08_final_peptide_matches_in_local_proteome.csv")
assert_true(matches and all(row["match_status"] == "found" for row in matches), "Not all final NKM peptides were found in the local proteome")
checks.append("final NKM peptides found in local proteome")

candidates = read_csv(PROC / "candidate_table_NKM_ABP_only.csv")
families = {row["family"] for row in candidates}
assert_true(families == {"NKM", "ABP"}, f"Unexpected candidate families: {families}")
assert_true(len(candidates) == 9, f"Expected 9 final candidates, observed {len(candidates)}")
descriptors = read_csv(PROC / "peptide_descriptors_NKM_ABP_only.csv")
assert_true({row["peptide"] for row in candidates} == {row["peptide"] for row in descriptors}, "Candidate and descriptor peptide sets differ")

for filename in ["cancer_viability_NKM_ABP_only.csv", "kidney_liver_counter_screen_NKM_ABP_only.csv"]:
    for row in read_csv(PROC / filename):
        expected_um = float(row["concentration_ug_ml"]) * 1000.0 / float(row["mw_g_mol"])
        observed_um = float(row["concentration_uM"])
        assert_true(math.isclose(expected_um, observed_um, rel_tol=1e-9, abs_tol=1e-9), f"Molar conversion mismatch in {filename}: {row}")

synthesis = read_csv(PROC / "supplementary_synthesis_manifest_NKM_ABP_only.csv")
docs_by_peptide: dict[str, set[str]] = {}
for row in synthesis:
    docs_by_peptide.setdefault(row["peptide"], set()).add(row["document_type"])
for peptide in {row["peptide"] for row in candidates}:
    assert_true({"COA", "HPLC", "MS"}.issubset(docs_by_peptide.get(peptide, set())), f"Missing synthesis document for {peptide}")
checks.append("candidate, descriptor, molar-conversion and synthesis tables are internally consistent")

excluded_numbers = [300, 301, 302, 304, 305, 321]
excluded_markers = [rf"\bACP{n}\b" for n in excluded_numbers] + [r"\bABP" + r"5\b"]
scan_suffixes = {".csv", ".md", ".py", ".txt"}
for base in [PROC, DATA2]:
    for path in base.rglob("*"):
        if path.is_file() and path.suffix.lower() in scan_suffixes:
            text = path.read_text(encoding="utf-8", errors="ignore")
            hits = [pat for pat in excluded_markers if re.search(pat, text)]
            assert_true(not hits, f"Excluded marker(s) {hits} found in {path}")
checks.append("excluded generated markers absent from processed CSV/MD/PY/TXT files")

print("ALL CHECKS PASSED")
for item in checks:
    print("-", item)
