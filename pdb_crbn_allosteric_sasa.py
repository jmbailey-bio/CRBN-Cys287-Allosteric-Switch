#!/usr/bin/env python3
"""Pillar 1: 3D Atomic-Resolution PDB Structural Forensics & 160-Point Shrake-Rupley SASA
for the Bidirectional CRBN Cys287 Allosteric Switch.

Downloads real mmCIF files from RCSB PDB into .cache/pdb/ (or BIO_API_CACHE_DIR if set),
identifies CRBN/DDB1/neosubstrate chains and ligands automatically, enforces strict parser
hygiene (occupancy > 0.0, altloc/insertion-code handling, dual-endpoint _struct_conn
covalent verification), executes an exact vectorized 160-point Fibonacci-sphere
Shrake-Rupley SASA calculation (probe 1.4 A, Bondi radii) with 960-point convergence audit,
and outputs:
  - crbn_pdb_sasa_summary.csv
  - crbn_cys287_pocket_contacts.csv
  - crbn_conformational_kinematics.csv
  - crbn_allo_exit_vectors.csv
  - crbn_resistance_3d_distances.csv
  - crbn_structural_forensics_audit.json
"""

from __future__ import annotations

import json
import math
import os
import ssl
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

try:
    import certifi
except ImportError:
    certifi = None

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

USER_AGENT = "CRBN-Cys287-Allosteric-Switch/1.1"

# 11 RCSB PDB structures covering open-trap VVD-105917, closure-agonist SB-405483,
# matched no-allosteric control, matched same-drug iberdomide open vs closed, and apo/closed references.
# Note on 38MJ chronology verified verbatim from _em_entity_assembly.details (line 4395 of 38MJ.cif):
# "DDB1delBPB-CRBN was first incubated with iberdomide on ice and then VVD-105917 was added in the
# complex for 30 minutes and then plunge frozen on grid in liquid ethane."
TARGET_PDBS: list[dict[str, str]] = [
    {"pdb_id": "38MG", "role": "VVD-105917 open-trap (2 min on ice, apo orthosteric)"},
    {"pdb_id": "38MJ", "role": "Iberdomide first, then VVD-105917 (+30 min; reopened/open-trapped)"},
    {"pdb_id": "9SFM", "role": "SB-405483 + Lenalidomide (X-ray closed)"},
    {"pdb_id": "9OTY", "role": "SB-405483 + DEG-47 + CK1alpha (closed)"},
    {"pdb_id": "9OUL", "role": "SB-405483 + DEG-47 (Ikaros ZF2 prep, closed)"},
    {"pdb_id": "9OUK", "role": "DEG-47 + Ikaros ZF2 (no-allosteric control, closed)"},
    {"pdb_id": "9V0C", "role": "Iberdomide + IKZF3 ubiquitylation assembly (closed)"},
    {"pdb_id": "9V09", "role": "Lenalidomide + IKZF3 ubiquitylation assembly (closed)"},
    {"pdb_id": "8D7U", "role": "Mezigdomide (CC-92480) linear DDB1 (closed)"},
    {"pdb_id": "8CVP", "role": "Apo CRBN-DDB1 (open reference)"},
    {"pdb_id": "8D7X", "role": "Apo CRBN-DDB1 hinged (open reference)"},
]

ALLOSTERIC_LIGANDS = {"A1D44", "A1CEG"}
ORTHOSTERIC_LIGANDS = {"8W7", "LVY", "A1CEK", "QFC", "EF2", "Y70", "A1AF4"}
PHYSIOLOGICAL_IONS = {"ZN"}

# Bondi van der Waals radii (Angstroms)
VDW_RADII: dict[str, float] = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
    "ZN": 1.39,
    "MG": 1.73,
    "FE": 1.40,
    "SE": 1.90,
}
PROBE_RADIUS = 1.40
N_SPHERE_POINTS = 160

# Strictly sourced 23-residue CRBN panel (canonical UniProt Q96SW2) clearly separating:
#   - Patient_MM_Variant: verbatim patient-observed MM CRBN mutations compiled in Chrisochoidou et al.
#     Blood 2025 (PMID:39841463 / PMC12824623 Suppl. Table 2, aggregating Kortum et al. Blood 2016
#     PMID:27458004, Barrio et al. Haematologica 2020 PMID:31558666, Gooding et al. Blood 2021
#     PMID:33443552, Jones et al. Leukemia 2021 PMID:34373585, and Egan et al. Br J Haematol 2013).
#   - Structural_Functional_Site: canonical structural/engineered functional benchmarks and
#     germline autosomal-recessive intellectual disability (MRT2A) sites (Sheereen et al. J Med Genet
#     2017 PMID:28143899 for homozygous C391R; Ito et al. Science 2010 PMID:20223979 for Y384A/W386A;
#     Chamberlain et al. NSMB 2014 PMID:25108355; Fischer et al. Nature 2014 PMID:25043012;
#     Watson et al. Science 2022 PMID:36378961).
RESISTANCE_RESIDUES: list[dict[str, Any]] = [
    # Allosteric switch anchor
    {"res_num": 287, "domain": "LON", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Cys287 cryptic allosteric switch anchor (covalent VVD-105917 PMID:42999073; SB-405483 wall PMID:41565821)"},
    # Verified patient-observed MM variants (PMC12824623 Suppl. Table 2 / PMID:39841463)
    {"res_num": 283, "domain": "LON", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.R283K (PMC12824623 Suppl. Table 2 / PMID:39841463; WT-like/orthosteric-neutral in MM1.S & KMS11 assays, yet directly contacts SB-405483 N27 at 2.71 A and VVD-105917 at 3.31-4.17 A)"},
    {"res_num": 314, "domain": "LON", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.I314S (VRF 11%, PMC12824623 Suppl. Table 2 / PMID:39841463; closure-exclusive contact residue 3.85 A from SB-405483 in 9SFM)"},
    {"res_num": 100, "domain": "LON", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.Q100* nonsense variant (PMC12824623 Suppl. Table 2 / PMID:39841463; canonical residue 100 in Q96SW2 and all 11 PDBs is Gln100)"},
    {"res_num": 326, "domain": "TBD", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.C326Y (CCF 89%) & p.C326G (VAF 71%), Zn-finger cysteine (PMID:39841463, PMID:31558666, PMID:27458004; p.C326G partial CELMoD-rescuable function)"},
    {"res_num": 347, "domain": "Sensor-Loop", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.A347V (CCF 93%, PMC12824623 Suppl. Table 2 / PMID:39841463; sensor-loop variant, WT-like in orthosteric assays)"},
    {"res_num": 352, "domain": "Sensor-Loop", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.P352S (VRF 2%, PMC12824623 / PMID:39841463; sensor-loop missense with partial IMiD loss and retained CELMoD activity)"},
    {"res_num": 366, "domain": "TBD", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.C366Y (VRF 29.5%, PMC12824623 / PMID:39841463; partial agent-dependent IMiD/CELMoD resistance)"},
    {"res_num": 381, "domain": "TBD", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.F381S (VR 7, partial LOF in PMC12824623) & p.F381C (VRF 7%, PMC12824623 / PMID:39841463; uncharacterized functionally)"},
    {"res_num": 397, "domain": "TBD", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.H397Y (VRF 6%, PMC12824623 / PMID:39841463; stabilizes Trp400, complete loss of IMiD/CELMoD function)"},
    {"res_num": 401, "domain": "TBD", "variant_category": "Patient_MM_Variant",
     "cited_alleles_and_source": "p.K401E (VRF 40%, PMC12824623 Suppl. Table 2 / PMID:39841463; adjacent to tri-Trp anchor Trp400)"},
    # Canonical structural & engineered functional sites (plus germline MRT2A C391R)
    {"res_num": 150, "domain": "LON", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Phe150 LON-orthosteric interface packing against CELMoD tail (7.40 A from 8W7 in 9V0C; adjacent patient variant G151V at CCF 8.9% in PMC12824623)"},
    {"res_num": 323, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Cys323 structural C4 Zn-finger cysteine stabilizing TBD fold (PMID:25043012)"},
    {"res_num": 353, "domain": "Sensor-Loop", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "His353 canonical sensor-loop H-bond donor mediating IMiD/neosubstrate ternary contacts (PMID:36378961)"},
    {"res_num": 377, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Glu377 canonical orthosteric rim contacting IMiD amine & neosubstrate beta-hairpin (PMID:25108355)"},
    {"res_num": 378, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "His378 canonical direct glutarimide H-bond partner in tri-Trp pocket (PMID:25108355, PMID:25043012)"},
    {"res_num": 380, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Trp380 canonical orthosteric tri-Trp cage anchor for glutarimide ring (PMID:25108355, PMID:25043012)"},
    {"res_num": 384, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Tyr384 classic engineered Y384A (YW/AA) thalidomide-binding-deficient control (PMID:20223979; also listed VRF 38% in PMC12824623 Suppl. Table 2)"},
    {"res_num": 386, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Trp386 canonical tri-Trp cage anchor; engineered p.W386A complete-LOF positive control in PMID:39841463 & PMID:20223979"},
    {"res_num": 388, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Val388 species-selectivity determinant (V388I mouse I391 equivalent) governing IKZF1/3 & CK1a degradation (PMID:25108355)"},
    {"res_num": 391, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Cys391 structural C4 Zn-finger cysteine; homozygous p.Cys391Arg causes autosomal-recessive intellectual disability (MRT2A, Sheereen et al. J Med Genet 2017 PMID:28143899)"},
    {"res_num": 394, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Cys394 structural C4 Zn-finger cysteine coordinating TBD fold (PMID:25043012)"},
    {"res_num": 400, "domain": "TBD", "variant_category": "Structural_Functional_Site",
     "cited_alleles_and_source": "Trp400 canonical orthosteric tri-Trp cage anchor for glutarimide ring (PMID:25108355, PMID:25043012)"},
]


def _ssl_context() -> ssl.SSLContext:
    if certifi is not None:
        return ssl.create_default_context(cafile=certifi.where())
    return ssl.create_default_context()


def fetch_url_cached(url: str, local_path: Path, sleep_s: float = 0.15) -> bytes:
    if local_path.exists() and local_path.stat().st_size > 0:
        return local_path.read_bytes()
    env_cache = os.environ.get("BIO_API_CACHE_DIR")
    if env_cache:
        alt = Path(env_cache) / "pdb_files" / local_path.name
        if alt.exists() and alt.stat().st_size > 0:
            raw = alt.read_bytes()
            local_path.write_bytes(raw)
            return raw
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60, context=_ssl_context()) as resp:
        raw = resp.read()
    local_path.write_bytes(raw)
    if env_cache:
        alt = Path(env_cache) / "pdb_files" / local_path.name
        alt.parent.mkdir(parents=True, exist_ok=True)
        alt.write_bytes(raw)
    time.sleep(sleep_s)
    return raw


def tokenize_cif_line(s: str) -> list[str]:
    toks: list[str] = []
    j = 0
    L = len(s)
    while j < L:
        while j < L and s[j] in " \t":
            j += 1
        if j >= L:
            break
        if s[j] in ('"', "'"):
            q = s[j]
            j += 1
            st = j
            while j < L and not (s[j] == q and (j + 1 == L or s[j + 1] in " \t")):
                j += 1
            toks.append(s[st:j])
            j += 1
        else:
            st = j
            while j < L and s[j] not in " \t":
                j += 1
            toks.append(s[st:j])
    return toks


def parse_cif_tables(path: Path, wanted: set[str]) -> dict[str, tuple[list[str], list[list[str]]]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    tables: dict[str, tuple[list[str], list[list[str]]]] = {}
    i, n = 0, len(lines)
    while i < n:
        s = lines[i].strip()
        if s == "loop_":
            i += 1
            cols: list[str] = []
            while i < n and lines[i].strip().startswith("_"):
                cols.append(lines[i].strip())
                i += 1
            if not cols:
                continue
            cat = cols[0].split(".")[0]
            if cat not in wanted:
                while i < n:
                    t = lines[i].strip()
                    if t == "loop_" or t.startswith("#") or t.startswith("_"):
                        break
                    i += 1
                continue
            rows: list[list[str]] = []
            buf: list[str] = []
            ncols = len(cols)
            while i < n:
                t = lines[i].strip()
                if not t or t.startswith("#") or t == "loop_" or t.startswith("_"):
                    break
                if t.startswith(";"):
                    txt = [t[1:]]
                    i += 1
                    while i < n and not lines[i].startswith(";"):
                        txt.append(lines[i])
                        i += 1
                    buf.append("\n".join(txt))
                    i += 1
                else:
                    buf.extend(tokenize_cif_line(t))
                    i += 1
                while len(buf) >= ncols:
                    rows.append(buf[:ncols])
                    buf = buf[ncols:]
            tables[cat] = (cols, rows)
        else:
            i += 1
    return tables


def parse_cif_scalar(path: Path, key: str) -> str:
    """Extract a single non-loop mmCIF key-value (supporting multiline semicolon strings)."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith(key):
            rest = s[len(key):].strip()
            if rest:
                return rest.strip("'\"")
            if i + 1 < len(lines) and lines[i + 1].startswith(";"):
                buf = [lines[i + 1][1:]]
                j = i + 2
                while j < len(lines) and not lines[j].startswith(";"):
                    buf.append(lines[j])
                    j += 1
                return " ".join(x.strip() for x in buf if x.strip())
    return ""


def fibonacci_sphere(n_points: int = N_SPHERE_POINTS) -> np.ndarray:
    idx = np.arange(n_points, dtype=np.float64)
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    y = 1.0 - (2.0 * (idx + 0.5) / n_points)
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = golden_angle * idx
    return np.column_stack((np.cos(theta) * r, y, np.sin(theta) * r))


UNIT_SPHERE = fibonacci_sphere(N_SPHERE_POINTS)


def compute_shrake_rupley_sasa(
    coords: np.ndarray,
    radii: np.ndarray,
    target_indices: np.ndarray | None = None,
    probe_radius: float = PROBE_RADIUS,
    unit_sphere: np.ndarray | None = None,
) -> np.ndarray:
    """Exact Fibonacci-sphere Shrake-Rupley SASA for target_indices against all atoms."""
    n_all = len(coords)
    if n_all == 0:
        return np.zeros(0, dtype=np.float64)
    sphere = UNIT_SPHERE if unit_sphere is None else unit_sphere
    ext_r = radii + probe_radius
    if target_indices is None:
        target_indices = np.arange(n_all, dtype=np.int64)
    if len(target_indices) == 0:
        return np.zeros(0, dtype=np.float64)

    tree = cKDTree(coords)
    max_r = float(np.max(ext_r))
    out = np.zeros(len(target_indices), dtype=np.float64)

    for out_i, idx in enumerate(target_indices):
        ci = coords[idx]
        ri = ext_r[idx]
        nbrs = tree.query_ball_point(ci, ri + max_r)
        nbrs = [j for j in nbrs if j != idx]
        if not nbrs:
            out[out_i] = 4.0 * math.pi * ri * ri
            continue
        nbr_arr = np.asarray(nbrs, dtype=np.int64)
        d_vec = coords[nbr_arr] - ci
        d2 = np.einsum("ij,ij->i", d_vec, d_vec)
        r_sum = ri + ext_r[nbr_arr]
        mask = d2 < (r_sum * r_sum)
        nbr_arr = nbr_arr[mask]
        if len(nbr_arr) == 0:
            out[out_i] = 4.0 * math.pi * ri * ri
            continue
        pts = ci + ri * sphere
        nbr_coords = coords[nbr_arr]
        nbr_r2 = ext_r[nbr_arr] ** 2
        diff = pts[:, None, :] - nbr_coords[None, :, :]
        dist2 = np.einsum("ijk,ijk->ij", diff, diff)
        occluded = np.any(dist2 < nbr_r2[None, :], axis=1)
        frac_exposed = float(np.mean(~occluded))
        out[out_i] = 4.0 * math.pi * ri * ri * frac_exposed
    return out


def kabsch_align(mobile: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Return (R, t, rmsd) mapping mobile @ R.T + t onto ref."""
    mc = mobile.mean(axis=0)
    rc = ref.mean(axis=0)
    P = mobile - mc
    Q = ref - rc
    H = P.T @ Q
    U, _S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    t = rc - mc @ R.T
    aligned = mobile @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - ref) ** 2, axis=1))))
    return R, t, rmsd


def crbn_domain_label(res_seq: int) -> str:
    if res_seq <= 80:
        return "N-term"
    if 81 <= res_seq <= 317:
        return "LON"
    if 341 <= res_seq <= 361:
        return "Sensor-Loop"
    return "TBD"


def load_structure(pdb_id: str) -> dict[str, Any]:
    cif_path = CACHE_DIR / f"{pdb_id}.cif"
    fetch_url_cached(f"https://files.rcsb.org/download/{pdb_id}.cif", cif_path)
    meta_path = CACHE_DIR / f"{pdb_id}.entry.json"
    meta_raw = fetch_url_cached(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", meta_path)
    meta = json.loads(meta_raw.decode("utf-8"))

    tables = parse_cif_tables(cif_path, {"_atom_site", "_struct_conn", "_entity"})
    cols, rows = tables["_atom_site"]
    ci = {c.split(".")[1]: idx for idx, c in enumerate(cols)}

    # Parser hygiene:
    # 1) Model 1 only; heavy atoms only (exclude H/D)
    # 2) Filter out zero-occupancy atoms (occupancy <= 0.0, e.g. 8 atoms in 9V0C/9V09)
    # 3) Handle insertion codes (pdbx_PDB_ins_code empty/'.'/'?') explicitly in atom key
    # 4) Select highest-occupancy conformer per unique (chain, seq, ins_code, comp, atom_name),
    #    breaking ties by altloc priority ('', '.', '?', 'A', then lexical)
    best_by_key: dict[tuple[str, str, str, str, str], tuple[tuple[int, float, str], dict[str, Any]]] = {}
    zero_occ_filtered = 0

    for r in rows:
        if "pdbx_PDB_model_num" in ci and r[ci["pdbx_PDB_model_num"]] not in ("1", "."):
            continue
        elem = r[ci["type_symbol"]].upper()
        if elem in ("H", "D"):
            continue
        grp = r[ci["group_PDB"]]
        comp = r[ci["label_comp_id"]]
        if grp == "HETATM" and comp not in (ALLOSTERIC_LIGANDS | ORTHOSTERIC_LIGANDS | PHYSIOLOGICAL_IONS):
            continue

        occ = 1.0
        if "occupancy" in ci and r[ci["occupancy"]] not in (".", "?"):
            occ = float(r[ci["occupancy"]])
        if occ <= 0.0:
            zero_occ_filtered += 1
            continue

        alt = r[ci["label_alt_id"]] if "label_alt_id" in ci else "."
        ins_raw = r[ci["pdbx_PDB_ins_code"]] if "pdbx_PDB_ins_code" in ci else "?"
        ins_code = "" if ins_raw in ("", ".", "?") else ins_raw
        ch = r[ci["auth_asym_id"]]
        seq_str = r[ci["auth_seq_id"]]
        atom_name = r[ci["label_atom_id"]]
        bfactor = (
            float(r[ci["B_iso_or_equiv"]])
            if "B_iso_or_equiv" in ci and r[ci["B_iso_or_equiv"]] not in (".", "?")
            else np.nan
        )

        # Priority: non-alternate or 'A' conformer with highest occupancy
        is_primary_alt = 1 if alt in ("", ".", "?", "A") else 0
        rank_key = (is_primary_alt, occ, "0" if alt in ("", ".", "?") else alt)
        atom_key = (ch, seq_str, ins_code, comp, atom_name)

        try:
            seq_num = int(seq_str)
        except ValueError:
            seq_num = -9999

        atom_rec = {
            "group": grp,
            "chain": ch,
            "res_seq": seq_num,
            "ins_code": ins_code,
            "res_name": comp,
            "atom_name": atom_name,
            "elem": elem,
            "x": float(r[ci["Cartn_x"]]),
            "y": float(r[ci["Cartn_y"]]),
            "z": float(r[ci["Cartn_z"]]),
            "occ": occ,
            "bfactor": bfactor,
            "radius": VDW_RADII.get(elem, 1.70),
        }
        prev = best_by_key.get(atom_key)
        if prev is None or (rank_key[0], rank_key[1]) > (prev[0][0], prev[0][1]):
            best_by_key[atom_key] = (rank_key, atom_rec)

    atoms = [v[1] for v in best_by_key.values()]

    # Identify CRBN chain automatically by conserved CYS287 + TRP380 + TRP386 signature
    ca_by_chain: dict[str, dict[int, str]] = {}
    for a in atoms:
        if a["group"] == "ATOM" and a["atom_name"] == "CA" and a["ins_code"] == "":
            ca_by_chain.setdefault(a["chain"], {})[a["res_seq"]] = a["res_name"]

    crbn_chain = None
    for ch, rmap in ca_by_chain.items():
        if rmap.get(287) == "CYS" and rmap.get(380) == "TRP" and rmap.get(386) == "TRP":
            crbn_chain = ch
            break
    if crbn_chain is None:
        raise RuntimeError(f"Could not locate canonical CRBN chain in {pdb_id}")

    # Strict dual-endpoint _struct_conn covalent check:
    # Matches ONLY explicit covalent bonds connecting CRBN Cys287.SG to an allosteric ligand atom (e.g., A1D44.C01)
    covalent_links: list[dict[str, Any]] = []
    if "_struct_conn" in tables:
        sc_cols, sc_rows = tables["_struct_conn"]
        sci = {c.split(".")[1]: idx for idx, c in enumerate(sc_cols)}
        for r in sc_rows:
            if r[sci["conn_type_id"]] == "covale":
                p1 = (r[sci["ptnr1_auth_asym_id"]], r[sci["ptnr1_label_comp_id"]],
                      r[sci["ptnr1_auth_seq_id"]], r[sci["ptnr1_label_atom_id"]])
                p2 = (r[sci["ptnr2_auth_asym_id"]], r[sci["ptnr2_label_comp_id"]],
                      r[sci["ptnr2_auth_seq_id"]], r[sci["ptnr2_label_atom_id"]])
                is_p1_c287 = (p1[0] == crbn_chain and p1[1] == "CYS" and p1[2] == "287" and p1[3] == "SG")
                is_p2_c287 = (p2[0] == crbn_chain and p2[1] == "CYS" and p2[2] == "287" and p2[3] == "SG")
                is_p1_allo = (p1[1] in ALLOSTERIC_LIGANDS)
                is_p2_allo = (p2[1] in ALLOSTERIC_LIGANDS)
                if (is_p1_c287 and is_p2_allo) or (is_p2_c287 and is_p1_allo):
                    lig_ep = p2 if is_p1_c287 else p1
                    covalent_links.append({
                        "p1": p1,
                        "p2": p2,
                        "ligand_comp": lig_ep[1],
                        "ligand_atom": lig_ep[3],
                        "cif_dist_A": float(r[sci["pdbx_dist_value"]]) if "pdbx_dist_value" in sci and r[sci["pdbx_dist_value"]] not in (".", "?") else np.nan,
                    })

    # Identify entities / neosubstrate
    entity_descs: list[str] = []
    if "_entity" in tables:
        ecols, erows = tables["_entity"]
        eci = {c.split(".")[1]: idx for idx, c in enumerate(ecols)}
        for r in erows:
            if r[eci["type"]] == "polymer":
                entity_descs.append(r[eci["pdbx_description"]])

    neosub = "None"
    for ch, rmap in ca_by_chain.items():
        if ch == crbn_chain:
            continue
        if len(rmap) == 10 and set(rmap.values()) == {"UNK"}:
            neosub = "Unregistered CRBN N-term (10 UNK, Ch C)"
        elif 20 <= len(rmap) <= 70:
            if any("ikaros" in d.lower() or "ikzf1" in d.lower() for d in entity_descs):
                neosub = f"IKZF1 ZF2 ({len(rmap)} aa, Ch {ch})"
            elif any("aiolos" in d.lower() or "ikzf3" in d.lower() for d in entity_descs):
                neosub = f"IKZF3 ZF2-3 ({len(rmap)} aa, Ch {ch})"
            elif "zinc finger" in " ".join(entity_descs).lower():
                neosub = f"IKZF ZF ({len(rmap)} aa, Ch {ch})"
        elif 200 <= len(rmap) <= 350 and any("casein kinase" in d.lower() for d in entity_descs):
            neosub = f"CK1alpha ({len(rmap)} aa, Ch {ch})"

    em_details = parse_cif_scalar(cif_path, "_em_entity_assembly.details")
    em_name = parse_cif_scalar(cif_path, "_em_entity_assembly.name")

    # Compute missing residue gap spans inside modeled CRBN range
    res_sorted = sorted(ca_by_chain[crbn_chain].keys())
    gaps = [f"{a + 1}-{b - 1}" for a, b in zip(res_sorted, res_sorted[1:]) if b - a > 1]

    return {
        "pdb_id": pdb_id,
        "method": meta.get("exptl", [{}])[0].get("method", ""),
        "resolution_A": float(meta.get("rcsb_entry_info", {}).get("resolution_combined", [np.nan])[0]),
        "release_date": str(meta.get("rcsb_accession_info", {}).get("initial_release_date", ""))[:10],
        "title": meta.get("struct", {}).get("title", ""),
        "em_assembly_name": em_name,
        "em_assembly_details": em_details,
        "atoms": atoms,
        "zero_occ_filtered": zero_occ_filtered,
        "crbn_chain": crbn_chain,
        "crbn_ca_map": ca_by_chain[crbn_chain],
        "crbn_gaps": gaps,
        "covalent_links": covalent_links,
        "neosubstrate": neosub,
        "entity_descs": entity_descs,
    }


def main() -> None:
    print("Loading and parsing 11 RCSB PDB mmCIF structures (strict occupancy>0 & dual-endpoint covalent checks)...")
    structs: dict[str, dict[str, Any]] = {}
    for item in TARGET_PDBS:
        pid = item["pdb_id"]
        st = load_structure(pid)
        st["role"] = item["role"]
        structs[pid] = st
        print(f"  {pid}: {st['method']} {st['resolution_A']:.2f} A | CRBN Ch {st['crbn_chain']} "
              f"({len(st['crbn_ca_map'])} CA, zero_occ_dropped={st['zero_occ_filtered']}) | neosub={st['neosubstrate']}")

    # Verify 38MJ exact addition order metadata
    assert "first incubated with iberdomide" in structs["38MJ"]["em_assembly_details"].lower(), (
        f"Unexpected 38MJ _em_entity_assembly.details: {structs['38MJ']['em_assembly_details']}"
    )
    # Verify canonical Gln100 in all 11 PDBs
    for pid, st in structs.items():
        if 100 in st["crbn_ca_map"]:
            assert st["crbn_ca_map"][100] == "GLN", f"Expected GLN100 in {pid}, got {st['crbn_ca_map'][100]}"

    # ------------------------------------------------------------------
    # PART A: LON-aligned conformational kinematics across all 11 PDBs
    # ------------------------------------------------------------------
    all_ca_sets = [set(st["crbn_ca_map"].keys()) for st in structs.values()]
    common_res = sorted(set.intersection(*all_ca_sets))
    common_lon = [r for r in common_res if 81 <= r <= 317]
    common_tbd_core = [r for r in common_res if 318 <= r <= 425 and not (341 <= r <= 361)]
    print(f"\nCommon alignment cores across all 11 PDBs: LON={len(common_lon)} CA, TBD-core={len(common_tbd_core)} CA")

    def get_ca_coords(st: dict[str, Any], res_list: list[int]) -> np.ndarray:
        ch = st["crbn_chain"]
        lookup = {
            a["res_seq"]: np.array([a["x"], a["y"], a["z"]], dtype=np.float64)
            for a in st["atoms"]
            if a["group"] == "ATOM" and a["chain"] == ch and a["atom_name"] == "CA" and a["ins_code"] == ""
        }
        return np.vstack([lookup[r] for r in res_list])

    ref_open_lon = get_ca_coords(structs["8CVP"], common_lon)
    ref_open_tbd = get_ca_coords(structs["8CVP"], common_tbd_core)
    ref_closed_lon = get_ca_coords(structs["8D7U"], common_lon)
    ref_closed_tbd = get_ca_coords(structs["8D7U"], common_tbd_core)

    R_cl, t_cl, _ = kabsch_align(ref_closed_lon, ref_open_lon)
    ref_closed_tbd_in_open_frame = ref_closed_tbd @ R_cl.T + t_cl

    pivot_res = [r for r in range(315, 321) if r in common_res] or [317, 318]
    pivot_open = get_ca_coords(structs["8CVP"], pivot_res).mean(axis=0)
    tbd_cen_open = ref_open_tbd.mean(axis=0)
    v_open_tbd = tbd_cen_open - pivot_open
    v_open_tbd /= np.linalg.norm(v_open_tbd)

    kinematics_rows: list[dict[str, Any]] = []
    for item in TARGET_PDBS:
        pid = item["pdb_id"]
        st = structs[pid]
        lon_pts = get_ca_coords(st, common_lon)
        tbd_pts = get_ca_coords(st, common_tbd_core)
        R, t, lon_rmsd = kabsch_align(lon_pts, ref_open_lon)

        tbd_in_lon = tbd_pts @ R.T + t
        tbd_rmsd_vs_8cvp = float(np.sqrt(np.mean(np.sum((tbd_in_lon - ref_open_tbd) ** 2, axis=1))))
        tbd_rmsd_vs_8d7u = float(np.sqrt(np.mean(np.sum((tbd_in_lon - ref_closed_tbd_in_open_frame) ** 2, axis=1))))
        _, _, tbd_internal_rmsd_vs_8cvp = kabsch_align(tbd_pts, ref_open_tbd)

        lon_cen = (lon_pts @ R.T + t).mean(axis=0)
        tbd_cen = tbd_in_lon.mean(axis=0)
        lon_tbd_dist = float(np.linalg.norm(tbd_cen - lon_cen))

        piv = (get_ca_coords(st, pivot_res) @ R.T + t).mean(axis=0)
        v_lon = lon_cen - piv
        v_tbd = tbd_cen - piv
        cos_hinge = np.clip(np.dot(v_lon, v_tbd) / (np.linalg.norm(v_lon) * np.linalg.norm(v_tbd)), -1.0, 1.0)
        hinge_angle_deg = float(math.degrees(math.acos(cos_hinge)))

        v_tbd_u = v_tbd / np.linalg.norm(v_tbd)
        tbd_swing_from_8cvp_deg = float(math.degrees(math.acos(np.clip(np.dot(v_tbd_u, v_open_tbd), -1.0, 1.0))))

        ca_lookup = {
            a["res_seq"]: np.array([a["x"], a["y"], a["z"]], dtype=np.float64)
            for a in st["atoms"]
            if a["group"] == "ATOM" and a["chain"] == st["crbn_chain"] and a["atom_name"] == "CA"
        }
        sg_287 = next(
            np.array([a["x"], a["y"], a["z"]], dtype=np.float64)
            for a in st["atoms"]
            if a["group"] == "ATOM" and a["chain"] == st["crbn_chain"] and a["res_seq"] == 287 and a["atom_name"] == "SG"
        )
        tri_trp_atoms = np.array([
            [a["x"], a["y"], a["z"]]
            for a in st["atoms"]
            if a["group"] == "ATOM" and a["chain"] == st["crbn_chain"] and a["res_seq"] in (380, 386, 400)
        ], dtype=np.float64)
        cys287_sg_to_tritrp_cen = float(np.linalg.norm(sg_287 - tri_trp_atoms.mean(axis=0)))
        cys287_ca_to_w380_ca = float(np.linalg.norm(ca_lookup[287] - ca_lookup[380]))

        conf_state = "OPEN" if tbd_rmsd_vs_8cvp < tbd_rmsd_vs_8d7u else "CLOSED"
        st["conf_state"] = conf_state

        nterm_lt70 = sorted([r for r in st["crbn_ca_map"] if r < 70])
        sloop_341_361 = sorted([r for r in st["crbn_ca_map"] if 341 <= r <= 361])

        kinematics_rows.append({
            "pdb_id": pid,
            "conformation_state": conf_state,
            "role": st["role"],
            "resolution_A": st["resolution_A"],
            "lon_core_rmsd_vs_8CVP_A": round(lon_rmsd, 3),
            "tbd_rmsd_in_lon_frame_vs_8CVP_A": round(tbd_rmsd_vs_8cvp, 3),
            "tbd_rmsd_in_lon_frame_vs_8D7U_A": round(tbd_rmsd_vs_8d7u, 3),
            "tbd_internal_rmsd_vs_8CVP_A": round(tbd_internal_rmsd_vs_8cvp, 3),
            "lon_tbd_centroid_dist_A": round(lon_tbd_dist, 3),
            "lon_tbd_hinge_angle_deg": round(hinge_angle_deg, 2),
            "tbd_swing_from_8CVP_deg": round(tbd_swing_from_8cvp_deg, 2),
            "cys287_ca_to_w380_ca_A": round(cys287_ca_to_w380_ca, 2),
            "cys287_sg_to_tritrp_centroid_A": round(cys287_sg_to_tritrp_cen, 2),
            "nterm_res_lt70_resolved": len(nterm_lt70),
            "sensor_loop_341_361_resolved": len(sloop_341_361),
            "sensor_loop_341_361_pct": round(100.0 * len(sloop_341_361) / 21.0, 1),
        })

    # ------------------------------------------------------------------
    # PART B: 160-point Shrake-Rupley SASA, Exit Vectors, Contact Map
    # ------------------------------------------------------------------
    summary_rows: list[dict[str, Any]] = []
    contact_rows: list[dict[str, Any]] = []
    exit_vector_rows: list[dict[str, Any]] = []

    for item in TARGET_PDBS:
        pid = item["pdb_id"]
        st = structs[pid]
        atoms = st["atoms"]
        ch_crbn = st["crbn_chain"]

        coords = np.array([[a["x"], a["y"], a["z"]] for a in atoms], dtype=np.float64)
        radii = np.array([a["radius"] for a in atoms], dtype=np.float64)

        crbn_idx = np.array([i for i, a in enumerate(atoms) if a["group"] == "ATOM" and a["chain"] == ch_crbn], dtype=np.int64)
        allo_idx = np.array([i for i, a in enumerate(atoms) if a["group"] == "HETATM" and a["res_name"] in ALLOSTERIC_LIGANDS], dtype=np.int64)
        ortho_idx = np.array([i for i, a in enumerate(atoms) if a["group"] == "HETATM" and a["res_name"] in ORTHOSTERIC_LIGANDS], dtype=np.int64)

        allo_name = atoms[allo_idx[0]]["res_name"] if len(allo_idx) > 0 else "None"
        ortho_name = atoms[ortho_idx[0]]["res_name"] if len(ortho_idx) > 0 else "None"

        target_holo = np.concatenate([crbn_idx, allo_idx, ortho_idx])
        sasa_holo_vals = compute_shrake_rupley_sasa(coords, radii, target_holo)
        sasa_holo_map = {int(idx): float(val) for idx, val in zip(target_holo, sasa_holo_vals)}

        if len(allo_idx) > 0:
            keep_no_allo = np.array([i for i in range(len(atoms)) if i not in set(allo_idx.tolist())], dtype=np.int64)
            old_to_new = {int(old): new for new, old in enumerate(keep_no_allo)}
            crbn_new_idx = np.array([old_to_new[int(i)] for i in crbn_idx], dtype=np.int64)
            sasa_no_allo_vals = compute_shrake_rupley_sasa(coords[keep_no_allo], radii[keep_no_allo], crbn_new_idx)
            sasa_apo_map = {int(old_i): float(val) for old_i, val in zip(crbn_idx, sasa_no_allo_vals)}
        else:
            sasa_apo_map = {int(i): sasa_holo_map[int(i)] for i in crbn_idx}

        cys287_idxs = [int(i) for i in crbn_idx if atoms[i]["res_seq"] == 287]
        cys287_sg_idx = next(i for i in cys287_idxs if atoms[i]["atom_name"] == "SG")
        cys287_holo = sum(sasa_holo_map[i] for i in cys287_idxs)
        cys287_apo = sum(sasa_apo_map[i] for i in cys287_idxs)
        cys287_sg_holo = sasa_holo_map[cys287_sg_idx]
        cys287_sg_apo = sasa_apo_map[cys287_sg_idx]

        sloop_sasa = sum(sasa_holo_map[int(i)] for i in crbn_idx if 341 <= atoms[i]["res_seq"] <= 361)
        tritrp_sasa = sum(sasa_holo_map[int(i)] for i in crbn_idx if atoms[i]["res_seq"] in (380, 386, 400))

        allo_sasa_cplx = np.nan
        allo_sasa_free = np.nan
        allo_bsa = np.nan
        allo_pct_buried = np.nan
        top_exit_atom = "None"
        top_exit_sasa = np.nan
        top_exit_dist_sg = np.nan
        min_sg_dist = np.nan
        nearest_allo_atom = "None"
        cov_verified = False

        if len(allo_idx) > 0:
            allo_sasa_free_arr = compute_shrake_rupley_sasa(coords[allo_idx], radii[allo_idx])
            allo_sasa_cplx_arr = np.array([sasa_holo_map[int(i)] for i in allo_idx], dtype=np.float64)
            allo_sasa_cplx = float(np.sum(allo_sasa_cplx_arr))
            allo_sasa_free = float(np.sum(allo_sasa_free_arr))
            allo_bsa = allo_sasa_free - allo_sasa_cplx
            allo_pct_buried = 100.0 * allo_bsa / allo_sasa_free if allo_sasa_free > 0 else np.nan

            sg_xyz = coords[cys287_sg_idx]
            dists_sg = np.linalg.norm(coords[allo_idx] - sg_xyz, axis=1)
            min_pos = int(np.argmin(dists_sg))
            min_sg_dist = float(dists_sg[min_pos])
            nearest_allo_atom = atoms[allo_idx[min_pos]]["atom_name"]
            # Dual-endpoint covalent verification: exact match to Cys287.SG AND nearest ligand atom (A1D44.C01)
            cov_verified = any(
                lk["ligand_comp"] == allo_name and lk["ligand_atom"] == nearest_allo_atom
                for lk in st["covalent_links"]
            ) and (min_sg_dist < 2.05)

            order = np.argsort(-allo_sasa_cplx_arr)
            best_pos = int(order[0])
            top_exit_atom = atoms[allo_idx[best_pos]]["atom_name"]
            top_exit_sasa = float(allo_sasa_cplx_arr[best_pos])
            top_exit_dist_sg = float(dists_sg[best_pos])

            for rank, k in enumerate(order, start=1):
                a = atoms[allo_idx[k]]
                s_cplx = float(allo_sasa_cplx_arr[k])
                s_free = float(allo_sasa_free_arr[k])
                exit_vector_rows.append({
                    "pdb_id": pid,
                    "allosteric_ligand": allo_name,
                    "conformation_state": st["conf_state"],
                    "rank": rank,
                    "atom_name": a["atom_name"],
                    "element": a["elem"],
                    "sasa_complex_A2": round(s_cplx, 2),
                    "sasa_free_A2": round(s_free, 2),
                    "pct_exposed_vs_free": round(100.0 * s_cplx / s_free, 1) if s_free > 0 else 0.0,
                    "dist_to_cys287_sg_A": round(float(dists_sg[k]), 2),
                })

            allo_xyz = coords[allo_idx]
            crbn_by_res: dict[int, list[int]] = {}
            for i in crbn_idx:
                crbn_by_res.setdefault(atoms[int(i)]["res_seq"], []).append(int(i))

            modality = "Open-Trap Covalent (VVD-105917)" if allo_name == "A1D44" else "Closure-Agonist Non-Covalent (SB-405483)"
            for rseq, ridxs in sorted(crbn_by_res.items()):
                r_xyz = coords[ridxs]
                dmat = np.linalg.norm(r_xyz[:, None, :] - allo_xyz[None, :, :], axis=2)
                min_d = float(np.min(dmat))
                n_cnt = int(np.sum(dmat <= 4.5))
                s_apo = sum(sasa_apo_map[i] for i in ridxs)
                s_holo = sum(sasa_holo_map[i] for i in ridxs)
                dsasa = s_apo - s_holo
                if min_d <= 4.5 or dsasa >= 1.0:
                    contact_rows.append({
                        "pdb_id": pid,
                        "allosteric_ligand": allo_name,
                        "modality": modality,
                        "res_seq": rseq,
                        "res_name": atoms[ridxs[0]]["res_name"],
                        "crbn_domain": crbn_domain_label(rseq),
                        "min_heavy_dist_A": round(min_d, 2),
                        "n_atom_pairs_le_4p5A": n_cnt,
                        "res_sasa_apo_A2": round(s_apo, 2),
                        "res_sasa_holo_A2": round(s_holo, 2),
                        "res_delta_sasa_A2": round(dsasa, 2),
                    })

        ortho_sasa_cplx = np.nan
        ortho_sasa_free = np.nan
        ortho_bsa = np.nan
        ortho_pct_buried = np.nan
        if len(ortho_idx) > 0:
            ortho_free_arr = compute_shrake_rupley_sasa(coords[ortho_idx], radii[ortho_idx])
            ortho_cplx_arr = np.array([sasa_holo_map[int(i)] for i in ortho_idx], dtype=np.float64)
            ortho_sasa_cplx = float(np.sum(ortho_cplx_arr))
            ortho_sasa_free = float(np.sum(ortho_free_arr))
            ortho_bsa = ortho_sasa_free - ortho_sasa_cplx
            ortho_pct_buried = 100.0 * ortho_bsa / ortho_sasa_free if ortho_sasa_free > 0 else np.nan

        res_seqs = sorted(st["crbn_ca_map"].keys())
        nterm_cnt = len([r for r in res_seqs if r < 70])
        sloop_cnt = len([r for r in res_seqs if 341 <= r <= 361])

        summary_rows.append({
            "pdb_id": pid,
            "method": st["method"],
            "resolution_A": st["resolution_A"],
            "release_date": st["release_date"],
            "conformation_state": st["conf_state"],
            "allosteric_ligand": allo_name,
            "orthosteric_ligand": ortho_name,
            "neosubstrate_modeled": st["neosubstrate"],
            "crbn_chain": ch_crbn,
            "crbn_ca_count": len(res_seqs),
            "crbn_res_range": f"{res_seqs[0]}-{res_seqs[-1]}",
            "nterm_res_lt70_count": nterm_cnt,
            "sensor_loop_341_361_count": sloop_cnt,
            "cys287_holo_sasa_A2": round(cys287_holo, 2),
            "cys287_apo_sasa_A2": round(cys287_apo, 2),
            "cys287_delta_sasa_A2": round(cys287_apo - cys287_holo, 2),
            "cys287_sg_holo_sasa_A2": round(cys287_sg_holo, 2),
            "cys287_sg_apo_sasa_A2": round(cys287_sg_apo, 2),
            "cys287_sg_delta_sasa_A2": round(cys287_sg_apo - cys287_sg_holo, 2),
            "allo_lig_heavy_atoms": int(len(allo_idx)),
            "allo_lig_sasa_complex_A2": round(allo_sasa_cplx, 2) if not np.isnan(allo_sasa_cplx) else np.nan,
            "allo_lig_sasa_free_A2": round(allo_sasa_free, 2) if not np.isnan(allo_sasa_free) else np.nan,
            "allo_lig_bsa_A2": round(allo_bsa, 2) if not np.isnan(allo_bsa) else np.nan,
            "allo_lig_pct_buried": round(allo_pct_buried, 1) if not np.isnan(allo_pct_buried) else np.nan,
            "allo_top_exit_atom": top_exit_atom,
            "allo_top_exit_sasa_A2": round(top_exit_sasa, 2) if not np.isnan(top_exit_sasa) else np.nan,
            "allo_top_exit_dist_cys287_sg_A": round(top_exit_dist_sg, 2) if not np.isnan(top_exit_dist_sg) else np.nan,
            "cys287_sg_to_allo_min_dist_A": round(min_sg_dist, 3) if not np.isnan(min_sg_dist) else np.nan,
            "cys287_sg_to_allo_nearest_atom": nearest_allo_atom,
            "covalent_bond_verified": cov_verified,
            "ortho_lig_heavy_atoms_resolved": int(len(ortho_idx)),
            "ortho_lig_sasa_complex_A2": round(ortho_sasa_cplx, 2) if not np.isnan(ortho_sasa_cplx) else np.nan,
            "ortho_lig_bsa_A2": round(ortho_bsa, 2) if not np.isnan(ortho_bsa) else np.nan,
            "ortho_lig_pct_buried": round(ortho_pct_buried, 1) if not np.isnan(ortho_pct_buried) else np.nan,
            "sensor_loop_sasa_A2": round(sloop_sasa, 2),
            "tri_trp_pocket_sasa_A2": round(tritrp_sasa, 2),
            "zero_occ_atoms_dropped": int(st["zero_occ_filtered"]),
        })

    df_contacts = pd.DataFrame(contact_rows)
    open_trap_res = set(df_contacts[(df_contacts["allosteric_ligand"] == "A1D44") & (df_contacts["min_heavy_dist_A"] <= 4.5)]["res_seq"])
    closure_res = set(df_contacts[(df_contacts["allosteric_ligand"] == "A1CEG") & (df_contacts["min_heavy_dist_A"] <= 4.5)]["res_seq"])

    def classify_contact(rseq: int) -> str:
        in_o = rseq in open_trap_res
        in_c = rseq in closure_res
        if in_o and in_c:
            return "Shared Allosteric Anchor"
        if in_o:
            return "Open-Trap Exclusive (VVD-105917)"
        if in_c:
            return "Closure-Agonist Exclusive (SB-405483)"
        return "Peripheral SASA Shadow (>4.5A)"

    df_contacts["contact_class"] = df_contacts["res_seq"].map(classify_contact)

    # ------------------------------------------------------------------
    # PART C: 3D Distance Mapping of Strictly Sourced Resistance & Functional Residues
    # ------------------------------------------------------------------
    def res_min_dist(st: dict[str, Any], res_seq: int, target_coords: np.ndarray) -> float:
        ch = st["crbn_chain"]
        r_pts = np.array([
            [a["x"], a["y"], a["z"]]
            for a in st["atoms"]
            if a["group"] == "ATOM" and a["chain"] == ch and a["res_seq"] == res_seq
        ], dtype=np.float64)
        if len(r_pts) == 0 or len(target_coords) == 0:
            return np.nan
        return float(np.min(np.linalg.norm(r_pts[:, None, :] - target_coords[None, :, :], axis=2)))

    def get_ligand_coords(st: dict[str, Any], comp_id: str) -> np.ndarray:
        return np.array([
            [a["x"], a["y"], a["z"]]
            for a in st["atoms"]
            if a["group"] == "HETATM" and a["res_name"] == comp_id
        ], dtype=np.float64)

    def get_cys287_sg(st: dict[str, Any]) -> np.ndarray:
        ch = st["crbn_chain"]
        return np.array([
            [a["x"], a["y"], a["z"]]
            for a in st["atoms"]
            if a["group"] == "ATOM" and a["chain"] == ch and a["res_seq"] == 287 and a["atom_name"] == "SG"
        ], dtype=np.float64)

    st_38mg = structs["38MG"]
    st_38mj = structs["38MJ"]
    st_9sfm = structs["9SFM"]
    st_9v0c = structs["9V0C"]

    res_dist_rows: list[dict[str, Any]] = []
    for rr in RESISTANCE_RESIDUES:
        rseq = rr["res_num"]
        res_name_pdb = st_9sfm["crbn_ca_map"].get(rseq) or st_9v0c["crbn_ca_map"].get(rseq) or "UNK"
        aa_title = res_name_pdb.capitalize()
        res_label = f"{aa_title}{rseq}"

        d_cys_38mj = res_min_dist(st_38mj, rseq, get_cys287_sg(st_38mj))
        d_cys_9sfm = res_min_dist(st_9sfm, rseq, get_cys287_sg(st_9sfm))
        d_vvd_38mg = res_min_dist(st_38mg, rseq, get_ligand_coords(st_38mg, "A1D44"))
        d_vvd_38mj = res_min_dist(st_38mj, rseq, get_ligand_coords(st_38mj, "A1D44"))
        d_sb_9sfm = res_min_dist(st_9sfm, rseq, get_ligand_coords(st_9sfm, "A1CEG"))
        d_len_9sfm = res_min_dist(st_9sfm, rseq, get_ligand_coords(st_9sfm, "LVY"))
        d_iber_9v0c = res_min_dist(st_9v0c, rseq, get_ligand_coords(st_9v0c, "8W7"))

        allo_vals = [x for x in (d_vvd_38mg, d_vvd_38mj, d_sb_9sfm) if not np.isnan(x)]
        ortho_vals = [x for x in (d_len_9sfm, d_iber_9v0c) if not np.isnan(x)]
        dist_allo_min = float(min(allo_vals)) if allo_vals else np.nan
        dist_ortho_min = float(min(ortho_vals)) if ortho_vals else np.nan
        orthogonal_to_allo = bool(dist_allo_min > 8.0 and dist_ortho_min <= 8.0)

        res_dist_rows.append({
            "residue_label": res_label,
            "res_num": rseq,
            "res_name_pdb": res_name_pdb,
            "domain": rr["domain"],
            "variant_category": rr["variant_category"],
            "cited_alleles_and_source": rr["cited_alleles_and_source"],
            "dist_c287_sg_38mj": round(d_cys_38mj, 2) if not np.isnan(d_cys_38mj) else np.nan,
            "dist_c287_sg_9sfm": round(d_cys_9sfm, 2) if not np.isnan(d_cys_9sfm) else np.nan,
            "dist_vvd_38mg": round(d_vvd_38mg, 2) if not np.isnan(d_vvd_38mg) else np.nan,
            "dist_vvd_38mj": round(d_vvd_38mj, 2) if not np.isnan(d_vvd_38mj) else np.nan,
            "dist_sb4_9sfm": round(d_sb_9sfm, 2) if not np.isnan(d_sb_9sfm) else np.nan,
            "dist_allo_min": round(dist_allo_min, 2) if not np.isnan(dist_allo_min) else np.nan,
            "dist_len_9sfm": round(d_len_9sfm, 2) if not np.isnan(d_len_9sfm) else np.nan,
            "dist_iber_9v0c": round(d_iber_9v0c, 2) if not np.isnan(d_iber_9v0c) else np.nan,
            "dist_ortho_min": round(dist_ortho_min, 2) if not np.isnan(dist_ortho_min) else np.nan,
            "structurally_orthogonal_to_cys287_pocket": orthogonal_to_allo,
        })

    # ------------------------------------------------------------------
    # PART D: Matched 19-Atom Iberdomide (8W7) BSA, B-Factors, O01/Lys324 Contacts,
    #         and 160-pt vs 960-pt SASA Convergence Audit
    # ------------------------------------------------------------------
    tbd_38mj = get_ca_coords(st_38mj, common_tbd_core)
    tbd_9v0c = get_ca_coords(st_9v0c, common_tbd_core)
    R_tbd, t_tbd, tbd_core_rmsd = kabsch_align(tbd_38mj, tbd_9v0c)

    w38_map = {a["atom_name"]: np.array([a["x"], a["y"], a["z"]]) for a in st_38mj["atoms"] if a["res_name"] == "8W7"}
    w9v_map = {a["atom_name"]: np.array([a["x"], a["y"], a["z"]]) for a in st_9v0c["atoms"] if a["res_name"] == "8W7"}
    shared_8w7_atoms = sorted(set(w38_map) & set(w9v_map))
    pts_38 = np.vstack([w38_map[k] for k in shared_8w7_atoms]) @ R_tbd.T + t_tbd
    pts_9v = np.vstack([w9v_map[k] for k in shared_8w7_atoms])
    iber_core_rmsd = float(np.sqrt(np.mean(np.sum((pts_38 - pts_9v) ** 2, axis=1))))

    # Matched 19-atom 8W7 core BSA in 9V0C (stripping the 14 tail atoms to compare identical 19 atoms)
    atoms_9v = st_9v0c["atoms"]
    coords_9v = np.array([[a["x"], a["y"], a["z"]] for a in atoms_9v], dtype=np.float64)
    radii_9v = np.array([a["radius"] for a in atoms_9v], dtype=np.float64)
    shared_set = set(shared_8w7_atoms)
    keep_9v_no_tail = np.array(
        [i for i, a in enumerate(atoms_9v) if not (a["res_name"] == "8W7" and a["atom_name"] not in shared_set)],
        dtype=np.int64,
    )
    o2n_9v = {int(o): n for n, o in enumerate(keep_9v_no_tail)}
    core19_9v_new = np.array(
        [o2n_9v[i] for i, a in enumerate(atoms_9v) if a["res_name"] == "8W7" and a["atom_name"] in shared_set],
        dtype=np.int64,
    )
    sasa_9v_19_cplx = float(np.sum(compute_shrake_rupley_sasa(coords_9v[keep_9v_no_tail], radii_9v[keep_9v_no_tail], core19_9v_new)))
    sasa_9v_19_free = float(np.sum(compute_shrake_rupley_sasa(coords_9v[keep_9v_no_tail][core19_9v_new], radii_9v[keep_9v_no_tail][core19_9v_new])))
    bsa_9v_19_matched = sasa_9v_19_free - sasa_9v_19_cplx

    # Also compute matched 19-atom 8W7 core BSA in 9V0C with IKZF3 chain I removed (CRBN/DDB1-only shielding vs ternary IKZF3 shielding)
    keep_9v_no_ikzf3 = np.array(
        [
            i for i, a in enumerate(atoms_9v)
            if not (a["res_name"] == "8W7" and a["atom_name"] not in shared_set)
            and a["chain"] != "I"
        ],
        dtype=np.int64,
    )
    o2n_9v_noi = {int(o): n for n, o in enumerate(keep_9v_no_ikzf3)}
    core19_9v_noi = np.array(
        [o2n_9v_noi[i] for i, a in enumerate(atoms_9v) if a["res_name"] == "8W7" and a["atom_name"] in shared_set],
        dtype=np.int64,
    )
    sasa_9v_19_cplx_no_ikzf3 = float(np.sum(compute_shrake_rupley_sasa(coords_9v[keep_9v_no_ikzf3], radii_9v[keep_9v_no_ikzf3], core19_9v_noi)))
    bsa_9v_19_no_ikzf3 = sasa_9v_19_free - sasa_9v_19_cplx_no_ikzf3

    # Also compute matched 19-atom 8W7 core BSA restricted strictly to CRBN residues modeled in BOTH 38MJ and 9V0C (isolating missing-loop effect)
    ch_38 = st_38mj["crbn_chain"]
    ch_9v = st_9v0c["crbn_chain"]
    common_crbn_res_38_9v = (
        {a["res_seq"] for a in st_38mj["atoms"] if a["group"] == "ATOM" and a["chain"] == ch_38}
        & {a["res_seq"] for a in atoms_9v if a["group"] == "ATOM" and a["chain"] == ch_9v}
    )
    atoms_38m = st_38mj["atoms"]
    coords_38m = np.array([[a["x"], a["y"], a["z"]] for a in atoms_38m], dtype=np.float64)
    radii_38m = np.array([a["radius"] for a in atoms_38m], dtype=np.float64)
    keep_38_shared = np.array(
        [
            i for i, a in enumerate(atoms_38m)
            if (a["res_name"] == "8W7" and a["atom_name"] in shared_set)
            or (a["group"] == "ATOM" and a["chain"] == ch_38 and a["res_seq"] in common_crbn_res_38_9v)
        ],
        dtype=np.int64,
    )
    o2n_38_sh = {int(o): n for n, o in enumerate(keep_38_shared)}
    core19_38_sh = np.array(
        [o2n_38_sh[i] for i, a in enumerate(atoms_38m) if a["res_name"] == "8W7" and a["atom_name"] in shared_set],
        dtype=np.int64,
    )
    sasa_38_sh_free = float(np.sum(compute_shrake_rupley_sasa(coords_38m[keep_38_shared][core19_38_sh], radii_38m[keep_38_shared][core19_38_sh])))
    sasa_38_sh_cplx = float(np.sum(compute_shrake_rupley_sasa(coords_38m[keep_38_shared], radii_38m[keep_38_shared], core19_38_sh)))
    bsa_38_19_shared_crbn = sasa_38_sh_free - sasa_38_sh_cplx

    keep_9v_shared = np.array(
        [
            i for i, a in enumerate(atoms_9v)
            if (a["res_name"] == "8W7" and a["atom_name"] in shared_set)
            or (a["group"] == "ATOM" and a["chain"] == ch_9v and a["res_seq"] in common_crbn_res_38_9v)
        ],
        dtype=np.int64,
    )
    o2n_9v_sh = {int(o): n for n, o in enumerate(keep_9v_shared)}
    core19_9v_sh = np.array(
        [o2n_9v_sh[i] for i, a in enumerate(atoms_9v) if a["res_name"] == "8W7" and a["atom_name"] in shared_set],
        dtype=np.int64,
    )
    sasa_9v_sh_cplx = float(np.sum(compute_shrake_rupley_sasa(coords_9v[keep_9v_shared], radii_9v[keep_9v_shared], core19_9v_sh)))
    bsa_9v_19_shared_crbn = sasa_9v_19_free - sasa_9v_sh_cplx

    # Also restrict strictly to the exact CRBN (res_seq, atom_name) heavy atoms modeled in BOTH 38MJ and 9V0C
    common_crbn_atoms_38_9v = (
        {(a["res_seq"], a["atom_name"]) for a in atoms_38m if a["group"] == "ATOM" and a["chain"] == ch_38}
        & {(a["res_seq"], a["atom_name"]) for a in atoms_9v if a["group"] == "ATOM" and a["chain"] == ch_9v}
    )
    keep_38_sh_atom = np.array(
        [
            i for i, a in enumerate(atoms_38m)
            if (a["res_name"] == "8W7" and a["atom_name"] in shared_set)
            or (a["group"] == "ATOM" and a["chain"] == ch_38 and (a["res_seq"], a["atom_name"]) in common_crbn_atoms_38_9v)
        ],
        dtype=np.int64,
    )
    o2n_38_sa = {int(o): n for n, o in enumerate(keep_38_sh_atom)}
    core19_38_sa = np.array(
        [o2n_38_sa[i] for i, a in enumerate(atoms_38m) if a["res_name"] == "8W7" and a["atom_name"] in shared_set],
        dtype=np.int64,
    )
    sasa_38_sa_cplx = float(np.sum(compute_shrake_rupley_sasa(coords_38m[keep_38_sh_atom], radii_38m[keep_38_sh_atom], core19_38_sa)))
    bsa_38_19_shared_atom = sasa_38_sh_free - sasa_38_sa_cplx

    keep_9v_sh_atom = np.array(
        [
            i for i, a in enumerate(atoms_9v)
            if (a["res_name"] == "8W7" and a["atom_name"] in shared_set)
            or (a["group"] == "ATOM" and a["chain"] == ch_9v and (a["res_seq"], a["atom_name"]) in common_crbn_atoms_38_9v)
        ],
        dtype=np.int64,
    )
    o2n_9v_sa = {int(o): n for n, o in enumerate(keep_9v_sh_atom)}
    core19_9v_sa = np.array(
        [o2n_9v_sa[i] for i, a in enumerate(atoms_9v) if a["res_name"] == "8W7" and a["atom_name"] in shared_set],
        dtype=np.int64,
    )
    sasa_9v_sa_cplx = float(np.sum(compute_shrake_rupley_sasa(coords_9v[keep_9v_sh_atom], radii_9v[keep_9v_sh_atom], core19_9v_sa)))
    bsa_9v_19_shared_atom = sasa_9v_19_free - sasa_9v_sa_cplx

    # B-factor audit in 38MJ and 9V0C
    def bfactor_stats(st: dict[str, Any], core_names: set[str]) -> dict[str, Any]:
        ch = st["crbn_chain"]
        lon_b = [a["bfactor"] for a in st["atoms"] if a["group"] == "ATOM" and a["chain"] == ch and 81 <= a["res_seq"] <= 317]
        tbd_b = [a["bfactor"] for a in st["atoms"] if a["group"] == "ATOM" and a["chain"] == ch and 318 <= a["res_seq"] <= 425]
        trp_b = [a["bfactor"] for a in st["atoms"] if a["group"] == "ATOM" and a["chain"] == ch and a["res_seq"] in (380, 386, 400)]
        w8_core_b = [a["bfactor"] for a in st["atoms"] if a["res_name"] == "8W7" and a["atom_name"] in core_names]
        w8_tail_b = [a["bfactor"] for a in st["atoms"] if a["res_name"] == "8W7" and a["atom_name"] not in core_names]
        res = {
            "lon_mean_B": round(float(np.nanmean(lon_b)), 1),
            "tbd_mean_B": round(float(np.nanmean(tbd_b)), 1),
            "tri_trp_mean_B": round(float(np.nanmean(trp_b)), 1),
            "8W7_core19_mean_B": round(float(np.nanmean(w8_core_b)), 1),
            "8W7_core19_min_max_B": [round(float(np.nanmin(w8_core_b)), 1), round(float(np.nanmax(w8_core_b)), 1)],
        }
        if w8_tail_b:
            res["8W7_tail14_mean_B"] = round(float(np.nanmean(w8_tail_b)), 1)
            res["8W7_tail14_min_max_B"] = [round(float(np.nanmin(w8_tail_b)), 1), round(float(np.nanmax(w8_tail_b)), 1)]
        return res

    # Exact O01 (2-OH) contacts across 9SFM, 9OUL, 9OTY
    def atom_contacts(st: dict[str, Any], comp: str, aname: str) -> dict[str, Any]:
        ch = st["crbn_chain"]
        pt = next(np.array([a["x"], a["y"], a["z"]]) for a in st["atoms"] if a["res_name"] == comp and a["atom_name"] == aname)
        crbn_a = [a for a in st["atoms"] if a["group"] == "ATOM" and a["chain"] == ch]
        all_d = sorted((float(np.linalg.norm(np.array([a["x"], a["y"], a["z"]]) - pt)), f"{a['res_name']}{a['res_seq']}.{a['atom_name']}", a["elem"]) for a in crbn_a)
        polar_d = [(round(d, 2), lbl) for d, lbl, el in all_d if el in ("N", "O", "S") and d <= 4.5]
        return {
            "nearest_heavy": [[round(d, 2), lbl] for d, lbl, _ in all_d[:5]],
            "nearest_polar_le_4p5A": polar_d[:5],
        }

    # Lys324 to A1D44.N17 in 38MG & 38MJ
    lys324_audit: dict[str, Any] = {}
    for pid in ("38MG", "38MJ"):
        st = structs[pid]
        ch = st["crbn_chain"]
        n17 = next(np.array([a["x"], a["y"], a["z"]]) for a in st["atoms"] if a["res_name"] == "A1D44" and a["atom_name"] == "N17")
        k324_atoms = [a for a in st["atoms"] if a["group"] == "ATOM" and a["chain"] == ch and a["res_seq"] == 324]
        nz = next(np.array([a["x"], a["y"], a["z"]]) for a in k324_atoms if a["atom_name"] == "NZ")
        min_pair = min((float(np.linalg.norm(np.array([a["x"], a["y"], a["z"]]) - n17)), a["atom_name"]) for a in k324_atoms)
        lys324_audit[pid] = {
            "Lys324_NZ_to_A1D44_N17_A": round(float(np.linalg.norm(nz - n17)), 2),
            "Lys324_min_heavy_to_A1D44_N17_A": round(min_pair[0], 2),
            "Lys324_nearest_atom_to_N17": min_pair[1],
        }

    # 160-pt vs 960-pt SASA convergence audit on 9SFM A1CEG/Cys287 AND 38MG Cys287
    atoms_9s = st_9sfm["atoms"]
    coords_9s = np.array([[a["x"], a["y"], a["z"]] for a in atoms_9s], dtype=np.float64)
    radii_9s = np.array([a["radius"] for a in atoms_9s], dtype=np.float64)
    allo_9s = np.array([i for i, a in enumerate(atoms_9s) if a["res_name"] == "A1CEG"], dtype=np.int64)
    c287_9s = np.array([i for i, a in enumerate(atoms_9s) if a["group"] == "ATOM" and a["chain"] == st_9sfm["crbn_chain"] and a["res_seq"] == 287], dtype=np.int64)
    keep_9s_no_allo = np.array([i for i in range(len(atoms_9s)) if i not in set(allo_9s.tolist())], dtype=np.int64)
    o2n_9s = {int(o): n for n, o in enumerate(keep_9s_no_allo)}
    c287_9s_new = np.array([o2n_9s[int(i)] for i in c287_9s], dtype=np.int64)

    atoms_38g = st_38mg["atoms"]
    coords_38g = np.array([[a["x"], a["y"], a["z"]] for a in atoms_38g], dtype=np.float64)
    radii_38g = np.array([a["radius"] for a in atoms_38g], dtype=np.float64)
    allo_38g = np.array([i for i, a in enumerate(atoms_38g) if a["res_name"] == "A1D44"], dtype=np.int64)
    c287_38g = np.array([i for i, a in enumerate(atoms_38g) if a["group"] == "ATOM" and a["chain"] == st_38mg["crbn_chain"] and a["res_seq"] == 287], dtype=np.int64)
    keep_38g_no_allo = np.array([i for i in range(len(atoms_38g)) if i not in set(allo_38g.tolist())], dtype=np.int64)
    o2n_38g = {int(o): n for n, o in enumerate(keep_38g_no_allo)}
    c287_38g_new = np.array([o2n_38g[int(i)] for i in c287_38g], dtype=np.int64)

    conv_audit: dict[str, Any] = {}
    for npts in (160, 960):
        sph = fibonacci_sphere(npts)
        sc = float(np.sum(compute_shrake_rupley_sasa(coords_9s, radii_9s, allo_9s, unit_sphere=sph)))
        sf = float(np.sum(compute_shrake_rupley_sasa(coords_9s[allo_9s], radii_9s[allo_9s], unit_sphere=sph)))
        ca = float(np.sum(compute_shrake_rupley_sasa(coords_9s[keep_9s_no_allo], radii_9s[keep_9s_no_allo], c287_9s_new, unit_sphere=sph)))
        ch_v = float(np.sum(compute_shrake_rupley_sasa(coords_9s, radii_9s, c287_9s, unit_sphere=sph)))
        ca_38 = float(np.sum(compute_shrake_rupley_sasa(coords_38g[keep_38g_no_allo], radii_38g[keep_38g_no_allo], c287_38g_new, unit_sphere=sph)))
        conv_audit[f"n_{npts}"] = {
            "A1CEG_complex_SASA_A2": round(sc, 2),
            "A1CEG_free_SASA_A2": round(sf, 2),
            "A1CEG_BSA_A2": round(sf - sc, 2),
            "A1CEG_pct_buried": round(100.0 * (sf - sc) / sf, 2),
            "Cys287_9SFM_apo_SASA_A2": round(ca, 2),
            "Cys287_9SFM_holo_SASA_A2": round(ch_v, 2),
            "Cys287_38MG_apo_SASA_A2": round(ca_38, 2),
        }
    conv_audit["abs_deltas_160_vs_960"] = {
        "Cys287_9SFM_holo_delta_A2": round(abs(conv_audit["n_960"]["Cys287_9SFM_holo_SASA_A2"] - conv_audit["n_160"]["Cys287_9SFM_holo_SASA_A2"]), 2),
        "Cys287_9SFM_apo_delta_A2": round(abs(conv_audit["n_960"]["Cys287_9SFM_apo_SASA_A2"] - conv_audit["n_160"]["Cys287_9SFM_apo_SASA_A2"]), 2),
        "A1CEG_complex_SASA_delta_A2": round(abs(conv_audit["n_960"]["A1CEG_complex_SASA_A2"] - conv_audit["n_160"]["A1CEG_complex_SASA_A2"]), 2),
        "Cys287_38MG_apo_delta_A2": round(abs(conv_audit["n_960"]["Cys287_38MG_apo_SASA_A2"] - conv_audit["n_160"]["Cys287_38MG_apo_SASA_A2"]), 2),
        "A1CEG_BSA_delta_A2": round(abs(conv_audit["n_960"]["A1CEG_BSA_A2"] - conv_audit["n_160"]["A1CEG_BSA_A2"]), 2),
        "A1CEG_free_SASA_delta_A2": round(abs(conv_audit["n_960"]["A1CEG_free_SASA_A2"] - conv_audit["n_160"]["A1CEG_free_SASA_A2"]), 2),
        "A1CEG_pct_buried_delta_pp": round(abs(conv_audit["n_960"]["A1CEG_pct_buried"] - conv_audit["n_160"]["A1CEG_pct_buried"]), 2),
    }

    # Open vs Closed Cys287 ratio statistics
    df_sum = pd.DataFrame(summary_rows)
    open_cys = df_sum[df_sum["conformation_state"] == "OPEN"]["cys287_apo_sasa_A2"]
    closed_cys = df_sum[df_sum["conformation_state"] == "CLOSED"]["cys287_apo_sasa_A2"]
    ratio_min = float(open_cys.min() / closed_cys.max())
    ratio_max = float(open_cys.max() / closed_cys.min())
    ratio_mean = float(open_cys.mean() / closed_cys.mean())

    bsa_38mj_19 = float(df_sum.loc[df_sum["pdb_id"] == "38MJ", "ortho_lig_bsa_A2"].iloc[0])
    bsa_9v0c_33 = float(df_sum.loc[df_sum["pdb_id"] == "9V0C", "ortho_lig_bsa_A2"].iloc[0])

    audit_payload = {
        "38MJ_em_entity_assembly_details": structs["38MJ"]["em_assembly_details"],
        "38MG_em_entity_assembly_name": structs["38MG"]["em_assembly_name"],
        "38MJ_missing_crbn_gaps": structs["38MJ"]["crbn_gaps"],
        "38MG_missing_crbn_gaps": structs["38MG"]["crbn_gaps"],
        "open_vs_closed_cys287_apo_sasa": {
            "open_min_A2": round(float(open_cys.min()), 2),
            "open_max_A2": round(float(open_cys.max()), 2),
            "open_mean_A2": round(float(open_cys.mean()), 2),
            "closed_min_A2": round(float(closed_cys.min()), 2),
            "closed_max_A2": round(float(closed_cys.max()), 2),
            "closed_mean_A2": round(float(closed_cys.mean()), 2),
            "ratio_min_fold": round(ratio_min, 2),
            "ratio_max_fold": round(ratio_max, 2),
            "ratio_mean_fold": round(ratio_mean, 2),
        },
        "iberdomide_38MJ_vs_9V0C": {
            "tbd_core_rmsd_A": round(tbd_core_rmsd, 3),
            "shared_19atom_core_rmsd_A": round(iber_core_rmsd, 3),
            "38MJ_19atom_BSA_A2": round(bsa_38mj_19, 2),
            "9V0C_matched_19atom_core_BSA_A2": round(bsa_9v_19_matched, 2),
            "9V0C_matched_19atom_pct_buried": round(100.0 * bsa_9v_19_matched / sasa_9v_19_free, 1),
            "matched_19atom_BSA_ratio_fold": round(bsa_9v_19_matched / bsa_38mj_19, 2),
            "9V0C_matched_19atom_CRBN_only_noIKZF3_BSA_A2": round(bsa_9v_19_no_ikzf3, 2),
            "9V0C_matched_19atom_CRBN_only_noIKZF3_pct_buried": round(100.0 * bsa_9v_19_no_ikzf3 / sasa_9v_19_free, 1),
            "matched_19atom_CRBN_only_BSA_ratio_fold": round(bsa_9v_19_no_ikzf3 / bsa_38mj_19, 2),
            "common_modeled_CRBN_residue_count": len(common_crbn_res_38_9v),
            "38MJ_19atom_shared_CRBN_BSA_A2": round(bsa_38_19_shared_crbn, 2),
            "9V0C_19atom_shared_CRBN_BSA_A2": round(bsa_9v_19_shared_crbn, 2),
            "shared_CRBN_19atom_BSA_delta_A2": round(bsa_9v_19_shared_crbn - bsa_38_19_shared_crbn, 2),
            "shared_CRBN_19atom_BSA_ratio_fold": round(bsa_9v_19_shared_crbn / bsa_38_19_shared_crbn, 2),
            "common_modeled_CRBN_atom_count": len(common_crbn_atoms_38_9v),
            "38MJ_19atom_shared_atom_BSA_A2": round(bsa_38_19_shared_atom, 2),
            "9V0C_19atom_shared_atom_BSA_A2": round(bsa_9v_19_shared_atom, 2),
            "shared_atom_19atom_BSA_delta_A2": round(bsa_9v_19_shared_atom - bsa_38_19_shared_atom, 2),
            "shared_atom_19atom_BSA_ratio_fold": round(bsa_9v_19_shared_atom / bsa_38_19_shared_atom, 2),
            "unequal_sidechain_atom_coverage_delta_A2": round(bsa_9v_19_shared_crbn - bsa_9v_19_shared_atom, 2),
            "9V0C_full_33atom_BSA_A2": round(bsa_9v0c_33, 2),
            "full_modeled_BSA_ratio_fold": round(bsa_9v0c_33 / bsa_38mj_19, 2),
            "38MJ_bfactors": bfactor_stats(st_38mj, shared_set),
            "9V0C_bfactors": bfactor_stats(st_9v0c, shared_set),
        },
        "A1CEG_O01_contacts": {
            pid: atom_contacts(structs[pid], "A1CEG", "O01") for pid in ("9SFM", "9OUL", "9OTY")
        },
        "A1CEG_N27_contacts": {
            pid: atom_contacts(structs[pid], "A1CEG", "N27") for pid in ("9SFM", "9OUL", "9OTY")
        },
        "Lys324_A1D44_N17_audit": lys324_audit,
        "sasa_convergence_9SFM_160_vs_960": conv_audit,
    }

    # Save CSVs & JSON
    df_kin = pd.DataFrame(kinematics_rows)
    df_exit = pd.DataFrame(exit_vector_rows)
    df_res = pd.DataFrame(res_dist_rows)

    df_sum.to_csv(BASE_DIR / "crbn_pdb_sasa_summary.csv", index=False)
    df_contacts.to_csv(BASE_DIR / "crbn_cys287_pocket_contacts.csv", index=False)
    df_kin.to_csv(BASE_DIR / "crbn_conformational_kinematics.csv", index=False)
    df_exit.to_csv(BASE_DIR / "crbn_allo_exit_vectors.csv", index=False)
    df_res.to_csv(BASE_DIR / "crbn_resistance_3d_distances.csv", index=False)
    (BASE_DIR / "crbn_structural_forensics_audit.json").write_text(json.dumps(audit_payload, indent=2) + "\n", encoding="utf-8")

    print("\n=== PILLAR 1: SASA SUMMARY ===")
    print(df_sum[[
        "pdb_id", "conformation_state", "allosteric_ligand", "orthosteric_ligand",
        "cys287_apo_sasa_A2", "cys287_holo_sasa_A2", "cys287_sg_apo_sasa_A2", "cys287_sg_holo_sasa_A2",
        "allo_lig_bsa_A2", "cys287_sg_to_allo_min_dist_A", "covalent_bond_verified", "zero_occ_atoms_dropped"
    ]].to_string(index=False))

    print("\n=== PILLAR 1: OPEN/CLOSED SASA RATIO & MATCHED 19-ATOM 8W7 AUDIT ===")
    print(json.dumps(audit_payload["open_vs_closed_cys287_apo_sasa"], indent=2))
    print(json.dumps(audit_payload["iberdomide_38MJ_vs_9V0C"], indent=2))
    print("9SFM 160 vs 960 convergence:", json.dumps(audit_payload["sasa_convergence_9SFM_160_vs_960"]))
    print("Lys324-A1D44.N17:", json.dumps(lys324_audit))

    print("\n=== PILLAR 1: STRICTLY SOURCED 23-RESIDUE RESISTANCE/FUNCTIONAL AUDIT ===")
    print(df_res[[
        "residue_label", "domain", "variant_category", "dist_c287_sg_38mj", "dist_c287_sg_9sfm",
        "dist_vvd_38mg", "dist_vvd_38mj", "dist_sb4_9sfm", "dist_allo_min", "dist_len_9sfm", "dist_iber_9v0c", "dist_ortho_min"
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
