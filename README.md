# Bidirectional Allosteric Control of the CRL4-CRBN E3 Ubiquitin Ligase via the Cryptic Cys287 Switch

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24917653.svg)](https://doi.org/10.5281/zenodo.24917653)

**Author:** Jacob M. Bailey, Independent Researcher (`jacob.michael.bailey@gmail.com`; ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint DOI:** [10.5281/zenodo.24917653](https://doi.org/10.5281/zenodo.24917653)  
**Preprint:** [CRBN_Cys287_Allosteric_Switch_Preprint.md](CRBN_Cys287_Allosteric_Switch_Preprint.md) | [CRBN_Cys287_Allosteric_Switch_Preprint.pdf](CRBN_Cys287_Allosteric_Switch_Preprint.pdf)  
**License:** [MIT](LICENSE) | **Citation:** [CITATION.cff](CITATION.cff)

> **Scope Notice:** This repository contains computational structural bioinformatics, cheminformatics, human-genetics, and retrospective public-database pharmacovigilance analyses prepared strictly for an academic research audience. All designed bidirectional Cys287 analogs (`CRBN-OFF-1`..`4`, `CRBN-ON-1`..`4`) are un-synthesized, un-assayed in silico hypotheses. Nothing herein constitutes medical advice, prescribing guidance, or experimental bench protocols.

---

## Overview & Key Empirical Findings

Two landmark 2026 structural studies demonstrated that a cryptic distal allosteric pocket centered on **Cys287** in the CRBN LON domain is mechanistically **sign-switchable**: non-covalent **SB-405483** (`PDB: 9SFM`, `9OTY`, `9OUL`; Dippon et al., *Nature* 2026, `PMID:41565821`) shifts CRBN toward its active closed conformation (`CRBNclosed`), whereas covalent acrylamide **VVD-105917** (`PDB: 38MG`, `38MJ`; Rizvi et al., *bioRxiv* 2026, `PMID:42999073`) locks CRBN in its inactive open state (`CRBNopen`) and pan-inhibits IMiD/CELMoD neosubstrate degradation—even reopening pre-formed iberdomide-bound CRBN (`38MJ`, incubated with iberdomide first, then VVD-105917 for 30 min). Building on these primary structural discoveries and the August 2026 ubiquitylation assemblies (`9V0C`/`9V09`; Deng et al.), this repository provides a fully reproducible four-pillar quantitative synthesis:

1. **Pillar 1 — Atomic-Resolution 3D PDB Forensics & 160-Point Shrake–Rupley SASA (`N = 11` PDBs, `2.39–3.40 Å`):**
   - **1.95–9.57× (Mean 3.80×) Cryptic Collapse of Cys287 Solvent Exposure:** Apo-stripped Cys287 SASA drops from **`74.99–96.22 Å²`** (`Sγ = 12.06–66.75 Å²`, `37.80–66.75 Å²` excluding hinged `8D7X`) in `CRBNopen` to **`10.05–38.53 Å²`** (`Sγ = 7.24–14.48 Å²`) across all 7 `CRBNclosed` structures (960-point SASA convergence deltas `0.11–6.71 Å²` across all 6 audited `9SFM`/`38MG` area metrics, `0.15` pp burial shift; 8 zero-occupancy atoms filtered from `9V0C`/`9V09`).
   - **29-Residue Sign-Switching Contact Map (`≤ 4.5 Å`):** Both chemotypes share **11 LON/TBD core anchors** (`L261, W264, D265, L268, R283, C287, L288, P289, M315, C318, P424`), but diverge sharply: covalently bound VVD-105917 (`Cys287.SG–A1D44.C01 = 1.767–1.818 Å`; `78.0–80.9%` buried) wedges against **4 open-trap-exclusive residues** (`Q260` [LON], `K324` [`3.23 Å` to `N17` in `38MG`, `4.98 Å` to `CD` / `6.98 Å` to `NZ` in `38MJ`], `L422`, `L423` [TBD]), whereas entombed SB-405483 (`98.5–99.7%` buried; `A1CEG.N27–R283.NH1 = 2.71–2.96 Å`; `O01` at `3.13 Å` to `Asp265.OD2` in `9OUL` / `3.58 Å` to `Ser339.OG` in `9SFM`) recruits **14 closure-exclusive residues** directly zipping the N-terminal **sensor loop (`L342–P345`)** onto LON (`8.8 Å` LON–TBD contraction; `43.1°` hinge closure; `59.9°` TBD swing).
   - **Same-Drug Iberdomide (`8W7`) Open vs. Closed Forensics (`38MJ` vs. `9V0C`):** In reopened `38MJ`, the 19-atom glutarimide–isoindolinone core stays docked (`2.17 Å` RMSD vs. `9V0C`), but the entire **14-heavy-atom benzyl-morpholine tail is disordered** (`19/33` vs. `33/33` atoms resolved), reducing **matched 19-atom core BSA from `389.92 Å²` (`1.87-fold`) in the full IKZF3 ternary complex to `328.21 Å²` (`1.57-fold`) without IKZF3, `303.30 Å²` (`1.45-fold`, `+94.66 Å²` shared-residue difference across 332 residues), and `289.56 Å²` (`1.39-fold`, `+80.92 Å²` atom-matched conformational residual across 2,310 common CRBN heavy atoms)** (vs. `208.64 Å²` in `38MJ`; full 33-atom BSA `471.04 Å²`, 2.26-fold), while leaving the tri-Trp cage 4.63-fold more exposed (`196.49` vs. `42.42 Å²`).

2. **Pillar 2 — RDKit Covalent Warhead Restoration & Eight 3D-Overlay-Verified Bidirectional Analogs (`0` Clashes `< 2.5 Å`):**
   - Restores intact free-drug **VVD-105917** (`C22H21FN2O3`, average `MW 380.42`, `cLogP 3.74`, `TPSA 62.56 Å²`, `QED 0.742`, `CNS MPO 4.62`) from crystallized saturated propionamide adduct `A1D44` (`C22H23FN2O3`, `MW 382.44`).
   - Validates **8 structure-guided in silico analogs** (`BasN = 0`, `PAINS = 0`, `0` Lipinski violations, canonical SMILES round-trip verified, and **automated rigid 3D Kabsch crystal-overlay verification confirming `0` clashes `< 2.5 Å`**): **Series A** open-trap off-switches (`CRBN-OFF-1` reversible-covalent `(E)`-2-cyano-3-cyclopropylacrylamide, `CRBN-OFF-2` α-fluoroacrylamide, `CRBN-OFF-3` but-2-ynamide [`QED 0.747`, `MPO 4.69`], and sterically isomorphic `CRBN-OFF-4` `2-methoxypyridin-3-yl` aza-isostere [`cLogP 3.13`, `MPO 5.21`, parent acrylamide retained]) and **Series B** closure co-agonists (`CRBN-ON-1` 4-F-benzyloxy aromatic CYP shield, exact `6-CN` regioisomer `CRBN-ON-2` `1H-6-cyanoindazole-3-carboxamide` [`Brenk = 0`, `6-CN` offset `0.17 Å` from `A1CEG.N27`], combined lead `CRBN-ON-3` `4-F + 1H-6-CN-indazole` [`Brenk = 0`], and sterically isomorphic pyrazine analog `CRBN-ON-4` [`cLogP 3.19`, `MPO 3.72`, `Brenk = 0`]).

3. **Pillar 3 — Real-World OpenFDA FAERS (Strictly Venous VTE; `N_global = 21,054,159`; `N_MM = 523,901`) & Live FDA Label Audit:**
   - Exact 12-PT venous MedDRA VTE definition (`.exact` matching; verified `0` hits on arterial control `10241807` and unlisted phrase `10037941`) confirms elevated disjoint IMiD class VTE reporting (`Any IMiD` vs. `bortezomib`, `OR = 1.55 [1.39–1.73]`, `p = 2.22 × 10⁻¹⁶`; neutropenia `OR = 0.78`), strong **dexamethasone co-reporting associations** for venous VTE (`Any IMiD OR = 1.86`; `Lenalidomide OR = 1.91`; `Pomalidomide OR = 1.80`) and severe infection/sepsis (`Any IMiD OR = 1.63`), and an **FDA Boxed Warning asymmetry** (`pomalidomide` vs. `lenalidomide` disjoint MM neutropenia `OR = 1.69 [1.63–1.76]`, `p = 8.90 × 10⁻¹⁶²`; `POMALYST` §5.5 vs. `REVLIMID` Boxed Warning reflecting `REVLIMID`'s 2005 del(5q) MDS `CK1α` regulatory history).

4. **Pillar 4 — Deduplicated Clinical Pipeline, CRL4 Human Genetics, & Strictly Sourced 3D Resistance Mapping:**
   - Live ClinicalTrials.gov v2 audit across 9 clinical CRBN degraders tallies **167 unique NCTs** (`173` raw agent-record matches; `6` cross-agent overlaps), including `100` active, `55` recruiting, `18` Phase 3/4 (noting `NCT07965841` vepdegestrant Phase 4 rollover study), `37` healthy-volunteer PK/condition studies, and **`28,226` total unique enrollment** (`8,546` actual + `19,680` estimated; 7/9 agents in Phase 3–4).
   - Live Open Targets v4 genetics contrasts heterozygous LOF tolerance of **`CRBN`** (`pLI = 6.77 × 10⁻¹⁶`, `LOEUF = 1.072`, `mis_z = −1.57`) against essential CRL4 subunits **`DDB1`** (`LOEUF = 0.201`), **`CUL4A`** (`0.255`), and **`CUL4B`** (`0.069`), balanced against biallelic `MRT2A` risk (`p.Arg419*`, `p.Cys391Arg`) and endogenous C-terminal cyclic-imide degron biology (`PMID:36261529`).
   - Strictly sourced 23-site 3D audit (`PMC12824623` Suppl. Table 2 patient MM variants separated from structural/functional controls) shows per-residue nearest allosteric-ligand distances (`Allo. Min`) span `12.29–20.09 Å` across the 5 orthosteric/sensor-loop patient MM sites (`Q100*`, `P352S`, `F381S/C`, `H397Y`, `K401E`; `12.29–25.22 Å` across all observed pairs) and `12.29–29.10 Å` (`12.29–37.65 Å` across all pairs) across all 14 orthosteric-adjacent patient + structural sites including `F150`, whereas two patient-observed LON variants—orthosteric-neutral **`p.R283K`** (`2.71 Å` to SB-405483 `N27`, `3.31–4.17 Å` to VVD-105917) and **`p.I314S`** (`3.85 Å` to SB-405483)—contact the Cys287 pocket directly.

---

## Publication Figures

| Figure | Description |
| :--- | :--- |
| ![Figure 1](figures/Figure1_CRBN_Cys287_SignSwitch_Structural_Forensics.png) | **Figure 1:** State-dependent Cys287 SASA collapse (`1.95–9.57×`), 29-residue sign-switching ΔSASA contact map, and LON–TBD conformational kinematics (`Δ = −8.8 Å`) across 11 PDBs. |
| ![Figure 2](figures/Figure2_CRBN_Iberdomide_OpenVsClosed_and_Pipeline.png) | **Figure 2:** 3D orthogonality of 23 strictly sourced CRBN sites + matched 19-atom iberdomide `38MJ` vs. `9V0C` forensics, deduplicated 167-NCT pipeline, and CRL4 human genetic constraint. |
| ![Figure 3](figures/Figure3_IMiD_MM_Stratified_FAERS_Forest_and_DDI.png) | **Figure 3:** Strictly MM-stratified OpenFDA FAERS MM-background-referenced forest plot (`N = 523,901`, exact 12-PT venous VTE) and disjoint co-reporting / head-to-head IMiD odds ratios. |
| ![Figure 4](figures/Figure4_CRBN_Cys287_Bidirectional_Analogs_2D_RDKit.png) | **Figure 4:** RDKit 2D structures and Crippen cLogP vs. TPSA physicochemical map of reference scaffolds and 8 zero-clash 3D-overlay-verified bidirectional Cys287 in silico analogs. |

---

## Reproducibility & Repository Layout

Every Python script is 100% standalone and portable (zero hardcoded local paths; automatic local `.cache/` with optional `BIO_API_CACHE_DIR` support). Reproduce the entire four-pillar pipeline from scratch using [`uv`](https://docs.astral.sh/uv/):

```bash
# Pillar 1: RCSB PDB 11-structure forensics, Shrake-Rupley SASA & 960-pt convergence
uv run --python 3.12 --with numpy --with scipy --with pandas --with certifi pdb_crbn_allosteric_sasa.py

# Pillar 2: RDKit warhead restoration & 8 3D-overlay-verified bidirectional analogs (0 clashes)
uv run --python 3.12 --with rdkit --with numpy --with scipy --with pandas --with certifi validate_crbn_allosteric_rdkit.py

# Pillar 3: Live OpenFDA FAERS (venous-specific VTE, MM-stratified + disjoint) & FDA labels
uv run --python 3.12 --with numpy --with scipy --with pandas --with certifi faers_crbn_analysis.py

# Pillar 4: Live deduplicated ClinicalTrials.gov v2 pipeline & Open Targets v4 human genetics
uv run --python 3.12 --with pandas --with certifi clinical_genetics_crbn_audit.py

# Pillar 5A: Regenerate all four 300-DPI print-legible figures from tracked CSV/JSON outputs
uv run --python 3.12 --with rdkit --with numpy --with pandas --with matplotlib --with pillow make_crbn_figures.py

# Pillar 5B: Compile typeset preprint PDF via headless Google Chrome / Chromium
uv run --python 3.12 --with markdown --with pymupdf build_pdf.py
```

### Tracked Empirical Datasets
- `crbn_pdb_sasa_summary.csv` — 11-PDB Shrake–Rupley SASA, Cys287 apo/holo exposure, ligand burial, zero-occupancy filtering, and dual-endpoint covalent verification.
- `crbn_cys287_pocket_contacts.csv` — Per-residue contact distances (`≤ 4.5 Å`) and ΔSASA across `A1D44` vs. `A1CEG`.
- `crbn_conformational_kinematics.csv` — Kabsch LON-aligned TBD RMSD, LON–TBD centroid distances, hinge angles, and sensor-loop completeness.
- `crbn_allo_exit_vectors.csv` — Per-atom complex/free SASA and distance to `Cys287.SG` on `A1D44` and `A1CEG`.
- `crbn_resistance_3d_distances.csv` — 3D minimum heavy-atom distances of 23 strictly sourced CRBN sites (`Patient_MM_Variant` vs. `Structural_Functional_Site`).
- `crbn_structural_forensics_audit.json` — Matched 19-atom `8W7` core BSA, B-factor audit (`38MJ` vs. `9V0C`), `A1CEG.O01`/`N27` & `Lys324` contacts, and 160- vs. 960-pt convergence check.
- `crbn_ligands_rdkit_benchmarks.csv` — RDKit descriptors, Wager CNS MPO, and PAINS/Brenk alerts for 10 benchmark CRBN ligands.
- `crbn_bidirectional_analogs_rdkit.csv` — RDKit validation, canonical isomeric SMILES, and rigid 3D Kabsch crystal-overlay clash metrics for `CRBN-OFF-1..4` and `CRBN-ON-1..4`.
- `faers_crbn_results.csv` — Global (`N = 21,054,159`) and strictly MM-stratified (`N = 523,901`) FAERS disproportionality (strictly venous VTE).
- `faers_crbn_ddi_audit.csv` — Mutually exclusive MM-stratified dexamethasone co-reporting associations and head-to-head IMiD Fisher tests.
- `faers_crbn_label_audit.csv` — Live OpenFDA prescribing label audit for `REVLIMID`, `POMALYST`, and `THALOMID`.
- `crbn_clinical_trials.csv` & `crbn_clinical_trials_dedup_summary.json` — Deduplicated live ClinicalTrials.gov v2 audit across 9 clinical CRBN degraders (`167` unique NCTs).
- `crbn_genetics_resistance.csv` & `crbn_opentargets_summary.json` — Open Targets v4 genetic constraint (`CRBN` vs. `DDB1`/`CUL4A`/`CUL4B`) and integrated resistance metadata.
