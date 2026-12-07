#!/usr/bin/env python3
"""Pillar 2: RDKit Physicochemical Profiling, Covalent Warhead Restoration,
and 3D-Overlay-Verified Bidirectional CRBN Cys287 Analog Validation.

Verifies PDB CCD SMILES for A1D44 (VVD-105917 post-addition covalent propionamide adduct)
vs. restored intact free-drug VVD-105917 (Michael-acceptor acrylamide anchored at Cys287 SG -> C01),
benchmarks allosteric ligands against clinical IMiDs/CELMoDs, and programmatically validates
8 redesigned structure-guided in-silico bidirectional analogs (4 Series A open-trapping off-switches +
4 Series B closure-promoting co-agonists) using BOTH RDKit descriptors (average MolWt, Crippen cLogP,
Wager CNS MPO with aliphatic basic-nitrogen SMARTS) AND automated rigid 3D Kabsch crystal-overlay
steric-clash verification against PDB 38MG (A1D44) and PDB 9SFM (A1CEG).

Outputs:
  - crbn_ligands_rdkit_benchmarks.csv
  - crbn_bidirectional_analogs_rdkit.csv
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors, rdMolTransforms

import pdb_crbn_allosteric_sasa as pbs

BASE_DIR = Path(__file__).resolve().parent

# Aliphatic basic-nitrogen SMARTS for Wager CNS MPO pKa estimation.
# Neutral, aromatic, and aryl-amine nitrogens (BasN = 0) are assigned pKa = 4.0 because all
# species with pKa <= 8.0 receive the full 1.0 desirability score in Wager's CNS MPO ramp.
SMARTS_ALIPH_AMINE = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")
SMARTS_MORPHOLINE = Chem.MolFromSmarts("N1CCOCC1")


def estimate_basic_nitrogen_and_pka(mol: Chem.Mol) -> tuple[int, float]:
    """Count aliphatic basic nitrogens (BasN) and estimate strongest basic pKa for CNS MPO."""
    matches = mol.GetSubstructMatches(SMARTS_ALIPH_AMINE)
    bas_n = len(matches)
    if bas_n == 0:
        return 0, 4.0  # neutral / weakly basic aromatic or aryl-amine (all pKa <= 8 score 1.0 in Wager MPO)
    morph_matches = {m[0] for m in mol.GetSubstructMatches(SMARTS_MORPHOLINE)}
    aliph_atoms = {m[0] for m in matches}
    non_morph_basic = aliph_atoms - morph_matches
    if non_morph_basic:
        return bas_n, 8.5
    return bas_n, 7.4


def wager_cns_mpo(mw: float, clogp: float, tpsa: float, hbd: int, pka_basic: float) -> tuple[float, float]:
    """Compute exact 6-component Wager et al. (2010) CNS MPO score (0.0-6.0) and estimated cLogD_7.4."""
    clogd = clogp - math.log10(1.0 + 10.0 ** (pka_basic - 7.4))

    def ramp_down(val: float, lo: float, hi: float) -> float:
        if val <= lo:
            return 1.0
        if val >= hi:
            return 0.0
        return (hi - val) / (hi - lo)

    def tpsa_score(val: float) -> float:
        if 40.0 <= val <= 90.0:
            return 1.0
        if val <= 20.0 or val >= 120.0:
            return 0.0
        if val < 40.0:
            return (val - 20.0) / 20.0
        return (120.0 - val) / 30.0

    s_clogp = ramp_down(clogp, 3.0, 5.0)
    s_clogd = ramp_down(clogd, 2.0, 4.0)
    s_mw = ramp_down(mw, 360.0, 500.0)
    s_tpsa = tpsa_score(tpsa)
    s_hbd = ramp_down(float(hbd), 0.5, 3.5)
    s_pka = ramp_down(pka_basic, 8.0, 10.0)
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 2), round(clogd, 2)


def build_filter_catalogs() -> tuple[FilterCatalog.FilterCatalog, FilterCatalog.FilterCatalog]:
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(pains_params), FilterCatalog.FilterCatalog(brenk_params)


PAINS_CAT, BRENK_CAT = build_filter_catalogs()


def compute_descriptors(record: dict[str, Any]) -> dict[str, Any]:
    """Compute exact RDKit descriptors (average MolWt via Descriptors.MolWt) and filter alerts."""
    smi_in = record["smiles"]
    mol = Chem.MolFromSmiles(smi_in)
    if mol is None:
        raise ValueError(f"RDKit failed to parse SMILES for {record['name']}: {smi_in}")
    Chem.SanitizeMol(mol)
    can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    mol_rt = Chem.MolFromSmiles(can_smi)
    if mol_rt is None or Chem.MolToSmiles(mol_rt, isomericSmiles=True, canonical=True) != can_smi:
        raise ValueError(f"Canonical SMILES round-trip failed for {record['name']}")

    mw = float(Descriptors.MolWt(mol))  # Average molecular weight (Da)
    clogp = float(Descriptors.MolLogP(mol))
    tpsa = float(Descriptors.TPSA(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    rotb = int(Lipinski.NumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed = float(QED.qed(mol))
    arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    chiral_centers = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    formal_charge = int(Chem.GetFormalCharge(mol))
    bas_n, pka_est = estimate_basic_nitrogen_and_pka(mol)
    cns_mpo, clogd = wager_cns_mpo(mw, clogp, tpsa, hbd, pka_est)

    pains_matches = [m.GetDescription() for m in PAINS_CAT.GetMatches(mol)]
    brenk_matches = [m.GetDescription() for m in BRENK_CAT.GetMatches(mol)]
    lipinski_viol = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)
    formula = rdMolDescriptors.CalcMolFormula(mol)

    out = dict(record)
    out.update({
        "canonical_smiles": can_smi,
        "formula": formula,
        "MW": round(mw, 2),
        "cLogP": round(clogp, 2),
        "cLogD_7p4_est": clogd,
        "TPSA": round(tpsa, 2),
        "HBD": hbd,
        "HBA": hba,
        "RotB": rotb,
        "Fsp3": round(fsp3, 3),
        "QED": round(qed, 3),
        "CNS_MPO": cns_mpo,
        "BasN": bas_n,
        "Est_Basic_pKa": pka_est,
        "FormalCharge": formal_charge,
        "AromaticRings": arom_rings,
        "ChiralCenters": chiral_centers,
        "PAINS_count": len(pains_matches),
        "PAINS_alerts": "; ".join(pains_matches) if pains_matches else "None",
        "Brenk_count": len(brenk_matches),
        "Brenk_alerts": "; ".join(brenk_matches) if brenk_matches else "None",
        "Lipinski_violations": lipinski_viol,
        "rdkit_roundtrip_ok": True,
    })
    return out


# ------------------------------------------------------------------
# Automated Rigid 3D Kabsch Crystal-Overlay Steric-Clash Verifier
# ------------------------------------------------------------------
def _build_3d_template(lig_atoms: list[dict[str, Any]], ref_smiles: str) -> Chem.Mol:
    rw = Chem.RWMol()
    for a in lig_atoms:
        atom = Chem.Atom(a["elem"].capitalize())
        atom.SetProp("pdb_name", a["atom_name"])
        rw.AddAtom(atom)
    coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=np.float64)
    n = len(lig_atoms)
    for i in range(n):
        for j in range(i + 1, n):
            if float(np.linalg.norm(coords[i] - coords[j])) <= 1.75:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    mol_graph = rw.GetMol()
    conf = Chem.Conformer(n)
    for i, c in enumerate(coords):
        conf.SetAtomPosition(i, (float(c[0]), float(c[1]), float(c[2])))
    mol_graph.AddConformer(conf, assignId=True)
    return AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(ref_smiles), mol_graph)


def _calc_dihed(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


class CrystalOverlayVerifier:
    """Evaluates 3D steric compatibility of Series A analogs in 38MG (A1D44) and Series B analogs in 9SFM (A1CEG)."""

    def __init__(self) -> None:
        self.st_38mg = pbs.load_structure("38MG")
        self.st_9sfm = pbs.load_structure("9SFM")

        self.prot_38mg = [a for a in self.st_38mg["atoms"] if a["group"] == "ATOM"]
        self.prot_38mg_no_sg = [
            a for a in self.prot_38mg
            if not (a["chain"] == self.st_38mg["crbn_chain"] and a["res_seq"] == 287 and a["atom_name"] == "SG")
        ]
        self.prot_38mg_no_sg_xyz = np.array([[a["x"], a["y"], a["z"]] for a in self.prot_38mg_no_sg], dtype=np.float64)
        self.lig_a1d44 = [a for a in self.st_38mg["atoms"] if a["group"] == "HETATM" and a["res_name"] == "A1D44"]
        self.tpl_a1d44 = _build_3d_template(
            self.lig_a1d44, "CCC(=O)N1CC[C@@H]([C@@H](C1)F)Oc2cc(cc(c2)c3ccccc3OC)C#N"
        )
        self.core_a_smarts = Chem.MolFromSmarts(
            "O=CN1CC[C@@H]([C@@H](F)C1)Oc2cc(C#N)cc([c,n]3[c,n][c,n][c,n][c,n][c,n]3OC)c2"
        )
        t_match_a = self.tpl_a1d44.GetSubstructMatch(self.core_a_smarts)
        t_conf_a = self.tpl_a1d44.GetConformer()
        self.t_xyz_a = [
            np.array([t_conf_a.GetAtomPosition(i).x, t_conf_a.GetAtomPosition(i).y, t_conf_a.GetAtomPosition(i).z])
            for i in t_match_a
        ]

        self.prot_9sfm = [a for a in self.st_9sfm["atoms"] if a["group"] == "ATOM"]
        self.prot_9sfm_xyz = np.array([[a["x"], a["y"], a["z"]] for a in self.prot_9sfm], dtype=np.float64)
        self.lig_a1ceg = [a for a in self.st_9sfm["atoms"] if a["group"] == "HETATM" and a["res_name"] == "A1CEG"]
        self.a1ceg_xyz = {a["atom_name"]: np.array([a["x"], a["y"], a["z"]], dtype=np.float64) for a in self.lig_a1ceg}
        self.arg283_nh1 = next(
            np.array([a["x"], a["y"], a["z"]], dtype=np.float64)
            for a in self.prot_9sfm
            if a["chain"] == self.st_9sfm["crbn_chain"] and a["res_seq"] == 283 and a["atom_name"] == "NH1"
        )
        self.n27_pos = self.a1ceg_xyz["N27"]

        self.d_c08_c09_o10_c11 = _calc_dihed(self.a1ceg_xyz["C08"], self.a1ceg_xyz["C09"], self.a1ceg_xyz["O10"], self.a1ceg_xyz["C11"])
        self.d_c09_o10_c11_c12 = _calc_dihed(self.a1ceg_xyz["C09"], self.a1ceg_xyz["O10"], self.a1ceg_xyz["C11"], self.a1ceg_xyz["C12"])
        self.d_o10_c11_c12_c13 = _calc_dihed(self.a1ceg_xyz["O10"], self.a1ceg_xyz["C11"], self.a1ceg_xyz["C12"], self.a1ceg_xyz["C13"])
        self.d_c05_n07_c08_c09 = _calc_dihed(self.a1ceg_xyz["C05"], self.a1ceg_xyz["N07"], self.a1ceg_xyz["C08"], self.a1ceg_xyz["C09"])
        self.d_c03_n04_c05_o06 = _calc_dihed(self.a1ceg_xyz["C03"], self.a1ceg_xyz["N04"], self.a1ceg_xyz["C05"], self.a1ceg_xyz["O06"])
        self.d_n04_c05_n07_c08 = _calc_dihed(self.a1ceg_xyz["N04"], self.a1ceg_xyz["C05"], self.a1ceg_xyz["N07"], self.a1ceg_xyz["C08"])

    def verify_series_a(self, smiles: str, n_confs: int = 40) -> dict[str, Any]:
        mol = Chem.MolFromSmiles(smiles)
        mm = mol.GetSubstructMatch(self.core_a_smarts)
        if not mm:
            raise ValueError(f"Series A core SMARTS did not match {smiles}")
        cmap = {
            ai: Chem.rdGeometry.Point3D(float(xyz[0]), float(xyz[1]), float(xyz[2]))
            for ai, xyz in zip(mm, self.t_xyz_a)
        }
        mol_h = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.SetCoordMap(cmap)
        AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params)
        mol_no_h = Chem.RemoveHs(mol_h)
        a_idxs = list(mm)
        t_pts = np.array(self.t_xyz_a, dtype=np.float64)

        best = None
        for cid in range(mol_no_h.GetNumConformers()):
            conf = mol_no_h.GetConformer(cid)
            all_xyz = np.array(
                [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                 for i in range(mol_no_h.GetNumAtoms())],
                dtype=np.float64,
            )
            R, t, core_rmsd = pbs.kabsch_align(all_xyz[a_idxs], t_pts)
            aligned = all_xyz @ R.T + t
            dmat = np.linalg.norm(aligned[:, None, :] - self.prot_38mg_no_sg_xyz[None, :, :], axis=2)
            mpl = np.min(dmat, axis=1)
            min_d = float(np.min(mpl))
            wli = int(np.argmin(mpl))
            wpi = int(np.argmin(dmat[wli]))
            c25 = int(np.sum(mpl < 2.5))
            c22 = int(np.sum(mpl < 2.2))
            score = (c22, c25, round(core_rmsd, 2) if core_rmsd > 0.4 else 0.0, -min_d)
            if best is None or score < best[0]:
                wp = self.prot_38mg_no_sg[wpi]
                lbl = f"{wp['res_name']}{wp['res_seq']}.{wp['atom_name']}"
                best = (score, core_rmsd, min_d, c25, lbl)

        _, rmsd, mind, c25, lbl = best
        return {
            "overlay_template_pdb": "38MG (A1D44, excl. Cys287.SG)",
            "overlay_core_rmsd_A": round(rmsd, 2),
            "min_protein_heavy_atom_dist_A": round(mind, 2),
            "nearest_protein_atom": lbl,
            "n_clashes_lt_2p5A": int(c25),
            "nitrile_N_to_Arg283_NH1_A": np.nan,
            "nitrile_N_to_A1CEG_N27_A": np.nan,
        }

    def verify_series_b(self, smiles: str, is_indazole: bool) -> dict[str, Any]:
        mol = Chem.MolFromSmiles(smiles)
        if is_indazole:
            patt_str = "N#Cc1ccc2c(c1)[n;H1,H0]nc2C(=O)Nc3[c,n][c,n][c,n][c,n]c3OCc4[c,n][c,n][c,n][c,n][c,n]4"
            pairs = [
                (0, "N27"), (1, "C26"), (2, "C24"), (3, "C23"), (4, "C22"), (5, "C03"), (6, "C02"), (7, "C25"),
                (10, "N04"), (11, "C05"), (12, "O06"), (13, "N07"),
                (14, "C08"), (15, "N21"), (16, "C20"), (17, "C19"), (18, "C18"), (19, "C09"),
                (20, "O10"), (21, "C11"), (22, "C12"), (23, "C13"), (24, "C14"), (25, "C15"), (26, "C16"), (27, "C17"),
            ]
            core_keys = [
                "N27", "C26", "C24", "C23", "C22", "C03", "C02", "C25", "N07",
                "C08", "N21", "C20", "C19", "C18", "C09", "O10", "C11", "C12", "C13", "C14", "C15", "C16", "C17",
            ]
        else:
            patt_str = "N#Cc1ccc(NC(=O)Nc2[c,n][c,n][c,n][c,n]c2OCc3[c,n][c,n][c,n][c,n][c,n]3)c([#8,#9])c1"
            pairs = [
                (0, "N27"), (1, "C26"), (2, "C24"), (3, "C23"), (4, "C22"), (5, "C03"), (6, "N04"), (7, "C05"), (8, "O06"),
                (9, "N07"), (10, "C08"), (11, "N21"), (12, "C20"), (13, "C19"), (14, "C18"), (15, "C09"),
                (16, "O10"), (17, "C11"), (18, "C12"), (19, "C13"), (20, "C14"), (21, "C15"), (22, "C16"), (23, "C17"),
                (24, "C02"), (25, "O01"), (26, "C25"),
            ]
            core_keys = [an for _, an in pairs]

        matches = mol.GetSubstructMatches(Chem.MolFromSmarts(patt_str))
        if not matches:
            raise ValueError(f"Series B SMARTS did not match {smiles}")

        mol_h = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        AllChem.EmbedMultipleConfs(mol_h, numConfs=15, params=params)
        mp = AllChem.MMFFGetMoleculeProperties(mol_h)
        nit_idxs = [
            a.GetIdx() for a in mol.GetAtoms()
            if a.GetAtomicNum() == 7 and any(b.GetBondType() == Chem.BondType.TRIPLE for b in a.GetBonds())
        ]

        best = None
        for m in matches:
            n2i = {an: m[pi] for pi, an in pairs}
            a_idxs = [n2i[k] for k in core_keys]
            t_pts = np.array([self.a1ceg_xyz[k] for k in core_keys], dtype=np.float64)
            am_angles = (0.0, 180.0) if is_indazole else (self.d_c03_n04_c05_o06,)
            c8_angles = (180.0, 0.0) if is_indazole else (self.d_n04_c05_n07_c08,)
            for cid in range(mol_h.GetNumConformers()):
                for d_am in am_angles:
                    for d_c8 in c8_angles:
                        mc = Chem.Mol(mol_h)
                        conf = mc.GetConformer(cid)
                        AllChem.MMFFGetMoleculeForceField(mc, mp, confId=cid).Minimize(maxIts=150)
                        rdMolTransforms.SetDihedralDeg(conf, n2i["C03"], n2i["N04"], n2i["C05"], n2i["O06"], d_am)
                        rdMolTransforms.SetDihedralDeg(conf, n2i["N04"], n2i["C05"], n2i["N07"], n2i["C08"], d_c8)
                        rdMolTransforms.SetDihedralDeg(conf, n2i["C05"], n2i["N07"], n2i["C08"], n2i["C09"], self.d_c05_n07_c08_c09)
                        rdMolTransforms.SetDihedralDeg(conf, n2i["C08"], n2i["C09"], n2i["O10"], n2i["C11"], self.d_c08_c09_o10_c11)
                        rdMolTransforms.SetDihedralDeg(conf, n2i["C09"], n2i["O10"], n2i["C11"], n2i["C12"], self.d_c09_o10_c11_c12)
                        rdMolTransforms.SetDihedralDeg(conf, n2i["O10"], n2i["C11"], n2i["C12"], n2i["C13"], self.d_o10_c11_c12_c13)

                        ff = AllChem.MMFFGetMoleculeForceField(mc, mp, confId=cid)
                        for a1, a2, a3, a4, ang in [
                            (n2i["C03"], n2i["N04"], n2i["C05"], n2i["O06"], d_am),
                            (n2i["N04"], n2i["C05"], n2i["N07"], n2i["C08"], d_c8),
                            (n2i["C05"], n2i["N07"], n2i["C08"], n2i["C09"], self.d_c05_n07_c08_c09),
                            (n2i["C08"], n2i["C09"], n2i["O10"], n2i["C11"], self.d_c08_c09_o10_c11),
                            (n2i["C09"], n2i["O10"], n2i["C11"], n2i["C12"], self.d_c09_o10_c11_c12),
                            (n2i["O10"], n2i["C11"], n2i["C12"], n2i["C13"], self.d_o10_c11_c12_c13),
                        ]:
                            ff.MMFFAddTorsionConstraint(a1, a2, a3, a4, False, ang - 15.0, ang + 15.0, 25.0)
                        ff.Minimize(maxIts=150)

                        all_xyz = np.array(
                            [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                             for i in range(mol.GetNumAtoms())],
                            dtype=np.float64,
                        )
                        # Test uniform Kabsch and N27-pinned Kabsch (anchoring the 2.71 A Arg283 H-bond)
                        for w_n27 in (0, 6):
                            anchor_subset = a_idxs + ([n2i["N27"], n2i["C26"]] * w_n27)
                            t_sub = np.array(
                                [self.a1ceg_xyz[k] for k in core_keys]
                                + ([self.a1ceg_xyz["N27"], self.a1ceg_xyz["C26"]] * w_n27),
                                dtype=np.float64,
                            )
                            R, t, _ = pbs.kabsch_align(all_xyz[anchor_subset], t_sub)
                            aligned = all_xyz @ R.T + t
                            rmsd = float(np.sqrt(np.mean(np.sum((aligned[a_idxs] - t_pts) ** 2, axis=1))))
                            dmat = np.linalg.norm(aligned[:, None, :] - self.prot_9sfm_xyz[None, :, :], axis=2)
                            mpl = np.min(dmat, axis=1)
                            min_d = float(np.min(mpl))
                            wli = int(np.argmin(mpl))
                            wpi = int(np.argmin(dmat[wli]))
                            c25 = int(np.sum(mpl < 2.5))
                            c22 = int(np.sum(mpl < 2.2))
                            narg = float(min(np.linalg.norm(aligned[ni] - self.arg283_nh1) for ni in nit_idxs))
                            nn27 = float(min(np.linalg.norm(aligned[ni] - self.n27_pos) for ni in nit_idxs))
                            score = (c22, c25, 0 if nn27 < 0.4 else 1, round(rmsd, 2), -min_d)
                            if best is None or score < best[0]:
                                wp = self.prot_9sfm[wpi]
                                lbl = f"{wp['res_name']}{wp['res_seq']}.{wp['atom_name']}"
                                best = (score, rmsd, min_d, c25, lbl, narg, nn27)

        _, rmsd, mind, c25, lbl, narg, nn27 = best
        return {
            "overlay_template_pdb": "9SFM (A1CEG)",
            "overlay_core_rmsd_A": round(rmsd, 2),
            "min_protein_heavy_atom_dist_A": round(mind, 2),
            "nearest_protein_atom": lbl,
            "n_clashes_lt_2p5A": int(c25),
            "nitrile_N_to_Arg283_NH1_A": round(narg, 2),
            "nitrile_N_to_A1CEG_N27_A": round(nn27, 2),
        }


# ------------------------------------------------------------------
# Reference Benchmark Compounds (All CCD SMILES live-verified from RCSB)
# ------------------------------------------------------------------
BENCHMARK_LIGANDS: list[dict[str, Any]] = [
    {
        "name": "VVD-105917 (Intact Acrylamide)",
        "ccd_id": "A1D44_intact",
        "pdb_ref": "38MG / 38MJ",
        "pocket": "Allosteric Cys287 (Open-Trap)",
        "modality": "Covalent Irreversible",
        "stereochem_note": "(3R,4S)-3-fluoropiperidine; (1M) denotes the bound axial conformer of this mono-ortho biphenyl (not an isolable room-temperature atropisomer); C01=C02 restored from A1D44 adduct",
        "smiles": "C=CC(=O)N1CC[C@@H]([C@@H](C1)F)Oc2cc(cc(c2)c3ccccc3OC)C#N",
    },
    {
        "name": "VVD-105917 Adduct (PDB A1D44)",
        "ccd_id": "A1D44",
        "pdb_ref": "38MG / 38MJ",
        "pocket": "Allosteric Cys287 (Open-Trap)",
        "modality": "Crystallized Covalent Adduct",
        "stereochem_note": "(3R,4S)-3-fluoropiperidine saturated propionamide adduct bound to Cys287 SG via C01 (1.77-1.82 A); (1M) bound biphenyl conformer",
        "smiles": "CCC(=O)N1CC[C@@H]([C@@H](C1)F)Oc2cc(cc(c2)c3ccccc3OC)C#N",
    },
    {
        "name": "SB-405483",
        "ccd_id": "A1CEG",
        "pdb_ref": "9SFM / 9OTY / 9OUL",
        "pocket": "Allosteric Cys287 (Closure Co-Agonist)",
        "modality": "Non-Covalent",
        "stereochem_note": "Achiral diaryl urea; C23 sits 3.44-3.87 A from Cys287 SG in entombed closed cavity (98.5-99.7% buried)",
        "smiles": "c1ccc(cc1)COc2cccnc2NC(=O)Nc3ccc(cc3O)C#N",
    },
    {
        "name": "Thalidomide",
        "ccd_id": "EF2",
        "pdb_ref": "4CI1 (S-enantiomer)",
        "pocket": "Orthosteric Tri-Trp",
        "modality": "FDA-Approved IMiD",
        "stereochem_note": "(3S)-glutarimide (racemizes in vivo)",
        "smiles": "c1ccc2c(c1)C(=O)N(C2=O)[C@H]3CCC(=O)NC3=O",
    },
    {
        "name": "Lenalidomide",
        "ccd_id": "LVY",
        "pdb_ref": "9SFM / 9V09",
        "pocket": "Orthosteric Tri-Trp",
        "modality": "FDA-Approved IMiD",
        "stereochem_note": "(3S)-glutarimide",
        "smiles": "c1cc2c(c(c1)N)CN(C2=O)[C@H]3CCC(=O)NC3=O",
    },
    {
        "name": "Pomalidomide",
        "ccd_id": "Y70",
        "pdb_ref": "4CI3 (S-enantiomer)",
        "pocket": "Orthosteric Tri-Trp",
        "modality": "FDA-Approved IMiD",
        "stereochem_note": "(3S)-glutarimide",
        "smiles": "c1cc2c(c(c1)N)C(=O)N(C2=O)[C@H]3CCC(=O)NC3=O",
    },
    {
        "name": "DEG-47",
        "ccd_id": "A1CEK",
        "pdb_ref": "9OTY / 9OUL / 9OUK",
        "pocket": "Orthosteric Tri-Trp",
        "modality": "Tool Orthosteric Glue",
        "stereochem_note": "(3S)-glutarimide benzamide",
        "smiles": "c1ccc(cc1)C(=O)Nc2ccc3c(c2)CN(C3=O)[C@H]4CCC(=O)NC4=O",
    },
    {
        "name": "Iberdomide",
        "ccd_id": "8W7",
        "pdb_ref": "38MJ (open) / 9V0C (closed)",
        "pocket": "Orthosteric Tri-Trp",
        "modality": "Phase 3 CELMoD",
        "stereochem_note": "(3S)-glutarimide; benzyl-morpholine tail disordered in 38MJ (19/33 atoms) vs ordered in 9V0C (33/33)",
        "smiles": "c1cc2c(c(c1)OCc3ccc(cc3)CN4CCOCC4)CN(C2=O)[C@H]5CCC(=O)NC5=O",
    },
    {
        "name": "Golcadomide",
        "ccd_id": "A1AF4",
        "pdb_ref": "Clinical Phase 3",
        "pocket": "Orthosteric Tri-Trp",
        "modality": "Phase 3 CELMoD",
        "stereochem_note": "(3S)-glutarimide",
        "smiles": "c1cc2c(c(c1)NCc3ccc(cc3F)CN4CC(C4)N5CCOCC5)C(=O)N(C2=O)[C@H]6CCC(=O)NC6=O",
    },
    {
        "name": "Mezigdomide",
        "ccd_id": "QFC",
        "pdb_ref": "8D7U",
        "pocket": "Orthosteric Tri-Trp",
        "modality": "Phase 3 CELMoD",
        "stereochem_note": "(3S)-glutarimide",
        "smiles": "c1cc2c(c(c1)OCc3ccc(cc3)CN4CCN(CC4)c5ccc(cc5F)C#N)CN(C2=O)[C@H]6CCC(=O)NC6=O",
    },
]


# ------------------------------------------------------------------
# 8 Structure-Guided, 3D-Overlay-Verified Bidirectional Cys287 Analogs
# ------------------------------------------------------------------
BIDIRECTIONAL_ANALOGS: list[dict[str, Any]] = [
    # SERIES A: Open-Trapping "Degrader Off-Switch / Rescue" Analogs (VVD-105917 scaffold)
    {
        "analog_id": "CRBN-OFF-1",
        "name": "CRBN-OFF-1 (Rev-Cov Cyanoacrylamide)",
        "series": "Series A: Open-Trap Off-Switch",
        "parent_scaffold": "VVD-105917 (38MG/38MJ)",
        "design_vector": "Warhead C01=C02->(E)-2-CN-3-cPr-acrylamide (O04 37.5 A2 / C01 16.6 A2 solvent channel)",
        "rationale": "Reversible-covalent (E)-2-cyano-3-cyclopropylacrylamide testing titratable washout rescue of acute degrader toxicity. Key med-chem caveats: tertiary piperidine amide A(1,3) allylic strain and two new diastereogenic centers upon Cys287 Michael addition require experimental kinetic/stereochemical profiling.",
        "smiles": "N#C/C(=C\\C1CC1)C(=O)N2CC[C@@H]([C@@H](C2)F)Oc3cc(cc(c3)c4ccccc4OC)C#N",
        "_overlay_mode": "series_a",
    },
    {
        "analog_id": "CRBN-OFF-2",
        "name": "CRBN-OFF-2 (Alpha-Fluoroacrylamide)",
        "series": "Series A: Open-Trap Off-Switch",
        "parent_scaffold": "VVD-105917 (38MG/38MJ)",
        "design_vector": "Warhead C02-H->C02-F (C02 12.8 A2 solvent face)",
        "rationale": "Alpha-fluoroacrylamide moderating intrinsic off-target thiol/GSH reactivity while preserving the intact (3R,4S)-3-fluoropiperidine biphenyl open-trap wedge; thiol addition generates a new alpha-fluoro stereocenter requiring diastereomer characterization.",
        "smiles": "C=C(F)C(=O)N1CC[C@@H]([C@@H](C1)F)Oc2cc(cc(c2)c3ccccc3OC)C#N",
        "_overlay_mode": "series_a",
    },
    {
        "analog_id": "CRBN-OFF-3",
        "name": "CRBN-OFF-3 (But-2-ynamide)",
        "series": "Series A: Open-Trap Off-Switch",
        "parent_scaffold": "VVD-105917 (38MG/38MJ)",
        "design_vector": "Warhead C01=C02->MeC#C linear alkyne (O04/C01/C02 solvent channel)",
        "rationale": "Linear but-2-ynamide electrophile (acalabrutinib-like attenuated thiol reactivity). 3D overlay shows zero clashes upon amide rotation (minD 3.23 A), whereas an unrotated planar sp axis projects toward Arg283, indicating piperidine-amide rotation/induced fit rather than a rigid drop-in swap.",
        "smiles": "CC#CC(=O)N1CC[C@@H]([C@@H](C1)F)Oc2cc(cc(c2)c3ccccc3OC)C#N",
        "_overlay_mode": "series_a",
    },
    {
        "analog_id": "CRBN-OFF-4",
        "name": "CRBN-OFF-4 (2-MeO-Pyridin-3-yl Aza-Isostere)",
        "series": "Series A: Open-Trap Off-Switch",
        "parent_scaffold": "VVD-105917 (38MG/38MJ)",
        "design_vector": "Distal 2'-MeO-Ph -> sterically isomorphic 2-MeO-pyridin-3-yl (zero added steric bulk; parent acrylamide retained)",
        "rationale": "Sterically isomorphic single CH->N aza-replacement inside the buried biphenyl pocket (core RMSD 0.09 A, minD 3.22 A, 0 clashes vs. severe Cys318 clash of bulky C21-substituents), lowering cLogP 3.74->3.13 and raising QED to 0.744 and CNS MPO to 5.21 while retaining the irreversible parent acrylamide warhead.",
        "smiles": "C=CC(=O)N1CC[C@@H]([C@@H](C1)F)Oc2cc(cc(c2)c3cccnc3OC)C#N",
        "_overlay_mode": "series_a",
    },
    # SERIES B: Closure-Promoting Co-Agonist Analogs (SB-405483 scaffold; ALL indazoles are 6-CN!)
    {
        "analog_id": "CRBN-ON-1",
        "name": "CRBN-ON-1 (4-F-Benzyloxy Aromatic Shield)",
        "series": "Series B: Closure Co-Agonist",
        "parent_scaffold": "SB-405483 (9SFM/9OTY/9OUL)",
        "design_vector": "Benzyloxy para-C15-F (1.5-2.3 A2 SASA in 9OTY/9OUL, 11.3-12.0 A from SG)",
        "rationale": "Para-fluorination on the benzyloxy phenyl ring blocking CYP-mediated aromatic para-hydroxylation (blocking benzylic O-debenzylation itself requires alpha-methylene modification/deuteration) while preserving the 2.71 A Arg283 nitrile anchor and sensor-loop L342-P345 contacts.",
        "smiles": "Fc1ccc(cc1)COc2cccnc2NC(=O)Nc3ccc(cc3O)C#N",
        "_overlay_mode": "series_b_urea",
    },
    {
        "analog_id": "CRBN-ON-2",
        "name": "CRBN-ON-2 (1H-6-CN-Indazole Bioisostere)",
        "series": "Series B: Closure Co-Agonist",
        "parent_scaffold": "SB-405483 (9SFM/9OTY/9OUL)",
        "design_vector": "2-OH-4-CN-aryl urea -> 1H-6-cyanoindazole-3-carboxamide (exact 6-CN regioisomer; N1-H preserved)",
        "rationale": "Exact 6-cyano regioisomer replacing the redox-labile 2-OH-aniline/urea pseudocycle (Brenk = 0, PAINS = 0). Unsubstituted N1-H eliminates the 1-Me...Leu268.CD1 clash while preserving an H-bond donor near Ser339.OG/Asp265.OD2 (3.13-3.58 A in 9OUL/9SFM) and projecting 6-CN squarely onto A1CEG.N27 (0.17 A offset; 2.56 A to Arg283.NH1; 0 clashes).",
        "smiles": "N#Cc1ccc2c(c1)[nH]nc2C(=O)Nc1ncccc1OCc1ccccc1",
        "_overlay_mode": "series_b_indazole",
    },
    {
        "analog_id": "CRBN-ON-3",
        "name": "CRBN-ON-3 (4-F + 1H-6-CN-Indazole Lead)",
        "series": "Series B: Closure Co-Agonist",
        "parent_scaffold": "SB-405483 / CRBN-ON-2 (9SFM/9OTY)",
        "design_vector": "Combined 4-F-benzyloxy shield + redox-clean 1H-6-cyanoindazole-3-carboxamide core",
        "rationale": "Combined Series B lead merging CRBN-ON-1's aromatic para-F metabolic shield with CRBN-ON-2's Brenk-clean 1H-6-cyanoindazole-3-carboxamide core (Brenk = 0, PAINS = 0, 0 Lipinski violations, core RMSD 0.41 A, 0 steric clashes, 6-CN offset 0.25 A from N27, 2.50 A to Arg283.NH1).",
        "smiles": "N#Cc1ccc2c(c1)[nH]nc2C(=O)Nc1ncccc1OCc1ccc(F)cc1",
        "_overlay_mode": "series_b_indazole",
    },
    {
        "analog_id": "CRBN-ON-4",
        "name": "CRBN-ON-4 (Pyrazine-Core 1H-6-CN-Indazole)",
        "series": "Series B: Closure Co-Agonist",
        "parent_scaffold": "SB-405483 / CRBN-ON-3 (9SFM/9OTY)",
        "design_vector": "Sterically isomorphic pyridine -> pyrazine aza-analog of CRBN-ON-3 (zero added steric bulk in 99.7%-buried pocket)",
        "rationale": "Sterically isomorphic pyridine-to-pyrazine core substitution lowering cLogP by 0.69 units vs. SB-405483 (3.88->3.19, CNS MPO 3.72, Brenk = 0, PAINS = 0) with zero extra steric bulk inside the 99.7%-buried 9SFM cavity (core RMSD 0.45 A, minD 2.52 A, 0 clashes, 6-CN offset 0.24 A from N27, 2.52 A to Arg283.NH1).",
        "smiles": "N#Cc1ccc2c(c1)[nH]nc2C(=O)Nc1nccnc1OCc1ccc(F)cc1",
        "_overlay_mode": "series_b_indazole",
    },
]


def main() -> None:
    verifier = CrystalOverlayVerifier()

    bench_rows = [compute_descriptors(r) for r in BENCHMARK_LIGANDS]
    analog_rows: list[dict[str, Any]] = []
    for rec in BIDIRECTIONAL_ANALOGS:
        mode = rec["_overlay_mode"]
        clean_rec = {k: v for k, v in rec.items() if not k.startswith("_")}
        row = compute_descriptors(clean_rec)
        if mode == "series_a":
            ov = verifier.verify_series_a(row["canonical_smiles"])
        elif mode == "series_b_urea":
            ov = verifier.verify_series_b(row["canonical_smiles"], is_indazole=False)
        elif mode == "series_b_indazole":
            ov = verifier.verify_series_b(row["canonical_smiles"], is_indazole=True)
        else:
            raise ValueError(f"Unknown overlay mode: {mode}")
        row.update(ov)
        analog_rows.append(row)

    df_bench = pd.DataFrame(bench_rows)
    df_analogs = pd.DataFrame(analog_rows)

    # Hard automated assertions: mass restoration, canonical SMILES round-trip, zero Lipinski/PAINS, zero 3D clashes!
    mw_intact = float(df_bench.loc[df_bench["ccd_id"] == "A1D44_intact", "MW"].iloc[0])
    mw_adduct = float(df_bench.loc[df_bench["ccd_id"] == "A1D44", "MW"].iloc[0])
    assert abs((mw_adduct - mw_intact) - 2.016) < 0.03, f"Unexpected mass diff: {mw_adduct - mw_intact}"
    assert all(df_analogs["rdkit_roundtrip_ok"]), "Analog round-trip failed"
    assert all(df_analogs["PAINS_count"] == 0), "PAINS alert triggered on analog"
    assert all(df_analogs["Lipinski_violations"] == 0), "Lipinski violation on analog"
    assert all(df_analogs["n_clashes_lt_2p5A"] == 0), (
        f"3D steric clash (<2.5 A) detected!\n{df_analogs[['analog_id', 'min_protein_heavy_atom_dist_A', 'nearest_protein_atom', 'n_clashes_lt_2p5A']]}"
    )

    df_bench.to_csv(BASE_DIR / "crbn_ligands_rdkit_benchmarks.csv", index=False)
    df_analogs.to_csv(BASE_DIR / "crbn_bidirectional_analogs_rdkit.csv", index=False)

    cols_show = ["name", "formula", "MW", "cLogP", "cLogD_7p4_est", "TPSA", "HBD", "HBA", "RotB",
                 "Fsp3", "QED", "CNS_MPO", "BasN", "PAINS_count", "Brenk_count", "Lipinski_violations"]
    print("=== PILLAR 2: CRBN LIGAND BENCHMARKS (RDKit, Average MolWt) ===")
    print(df_bench[cols_show].to_string(index=False))

    print("\n=== PILLAR 2: 8 3D-OVERLAY-VERIFIED BIDIRECTIONAL CYS287 ANALOGS (ZERO CLASHES) ===")
    print(df_analogs[[
        "analog_id", "formula", "MW", "cLogP", "TPSA", "HBD", "HBA", "Fsp3", "QED", "CNS_MPO",
        "Brenk_alerts", "overlay_core_rmsd_A", "min_protein_heavy_atom_dist_A",
        "nearest_protein_atom", "n_clashes_lt_2p5A", "nitrile_N_to_Arg283_NH1_A", "nitrile_N_to_A1CEG_N27_A",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
