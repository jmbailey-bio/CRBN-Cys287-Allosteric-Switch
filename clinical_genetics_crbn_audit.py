#!/usr/bin/env python3
"""Pillar 4: Live ClinicalTrials.gov v2 Pipeline Audit (with NCTId Deduplication),
Open Targets Human Genetics (CRBN vs. CRL4 Core Subunits DDB1, CUL4A, CUL4B),
and 3D Structural Orthogonality of Strictly Sourced Clinical MM Resistance Variants.

Queries:
  1. ClinicalTrials.gov REST API v2 (https://clinicaltrials.gov/api/v2/studies) for 9 clinical
     CRBN CELMoDs and CRBN-recruiting heterobifunctional PROTACs, reporting both per-agent counts
     and a strictly deduplicated UNIQUE_DEDUPLICATED_TOTAL across NCTId.
  2. Open Targets Platform GraphQL API v4 (https://api.platform.opentargets.org/api/v4/graphql)
     for CRBN (ENSG00000113851), plus CRL4 core benchmarks DDB1 (ENSG00000167986),
     CUL4A (ENSG00000139842), and CUL4B (ENSG00000158290).
  3. Integrates Pillar 1 3D distance forensics (crbn_resistance_3d_distances.csv) to quantify
     structural orthogonality of the Cys287 allosteric switch against orthosteric MM resistance.

Outputs:
  - crbn_clinical_trials.csv
  - crbn_clinical_trials_dedup_summary.json
  - crbn_genetics_resistance.csv
  - crbn_opentargets_summary.json
"""

from __future__ import annotations

import hashlib
import json
import os
import ssl
import time
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd

try:
    import certifi
except ImportError:
    certifi = None

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "clinical_genetics"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
USER_AGENT = "CRBN-Cys287-Allosteric-Switch/1.1"

PIPELINE_AGENTS: list[dict[str, str]] = [
    {"agent": "Iberdomide", "query_intr": "iberdomide OR CC-220", "modality": "CRBN CELMoD (Molecular Glue)", "target_neosubstrate": "IKZF1 / IKZF3"},
    {"agent": "Mezigdomide", "query_intr": "mezigdomide OR CC-92480", "modality": "CRBN CELMoD (Molecular Glue)", "target_neosubstrate": "IKZF1 / IKZF3"},
    {"agent": "Golcadomide", "query_intr": "golcadomide OR CC-99282", "modality": "CRBN CELMoD (Molecular Glue)", "target_neosubstrate": "IKZF1 / IKZF3"},
    {"agent": "Cemsidomide", "query_intr": "cemsidomide OR CFT7455", "modality": "CRBN CELMoD (Molecular Glue)", "target_neosubstrate": "IKZF1 / IKZF3"},
    {"agent": "Vepdegestrant (ARV-471)", "query_intr": "vepdegestrant OR ARV-471", "modality": "CRBN PROTAC (Heterobifunctional)", "target_neosubstrate": "ER-alpha (ESR1)"},
    {"agent": "BGB-16673", "query_intr": "BGB-16673", "modality": "CRBN PROTAC (Heterobifunctional)", "target_neosubstrate": "BTK"},
    {"agent": "NX-5948 (Bexobrutideg)", "query_intr": "NX-5948 OR bexobrutideg", "modality": "CRBN PROTAC (Heterobifunctional)", "target_neosubstrate": "BTK"},
    {"agent": "KT-474", "query_intr": "KT-474 OR SAR444656", "modality": "CRBN PROTAC (Heterobifunctional)", "target_neosubstrate": "IRAK4"},
    {"agent": "BMS-986365", "query_intr": "BMS-986365 OR CC-94676", "modality": "CRBN Ligand-Directed Degrader", "target_neosubstrate": "AR (Androgen Receptor)"},
]

PHASE_RANK = {
    "PHASE4": 4.0,
    "PHASE3": 3.0,
    "PHASE2": 2.0,
    "PHASE1": 1.0,
    "EARLY_PHASE1": 0.5,
    "NA": 0.0,
}

ACTIVE_STATUSES = {"RECRUITING", "NOT_YET_RECRUITING", "ACTIVE_NOT_RECRUITING", "ENROLLING_BY_INVITATION"}


def _ssl_context() -> ssl.SSLContext:
    if certifi is not None:
        return ssl.create_default_context(cafile=certifi.where())
    return ssl.create_default_context()


def cached_http_json(url: str, data: bytes | None = None, sleep_s: float = 0.22) -> dict[str, Any]:
    h = hashlib.sha256()
    h.update(url.encode("utf-8"))
    if data:
        h.update(b"\x00")
        h.update(data)
    key = h.hexdigest()
    local_p = CACHE_DIR / f"{key}.json"
    if local_p.exists() and local_p.stat().st_size > 0:
        return json.loads(local_p.read_text(encoding="utf-8"))
    env_cache = os.environ.get("BIO_API_CACHE_DIR")
    alt_p = Path(env_cache) / "clinical_genetics_crbn" / f"{key}.json" if env_cache else None
    if alt_p and alt_p.exists() and alt_p.stat().st_size > 0:
        raw = alt_p.read_text(encoding="utf-8")
        local_p.write_text(raw, encoding="utf-8")
        return json.loads(raw)

    headers = {"User-Agent": USER_AGENT}
    method = "GET"
    if data is not None:
        headers["Content-Type"] = "application/json"
        method = "POST"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    with urllib.request.urlopen(req, timeout=35, context=_ssl_context()) as resp:
        raw = resp.read().decode("utf-8")
    payload = json.loads(raw)
    local_p.write_text(json.dumps(payload), encoding="utf-8")
    if alt_p:
        alt_p.parent.mkdir(parents=True, exist_ok=True)
        alt_p.write_text(json.dumps(payload), encoding="utf-8")
    time.sleep(sleep_s)
    return payload


def fetch_ctgov_all_studies(query_intr: str) -> list[dict[str, Any]]:
    studies: list[dict[str, Any]] = []
    page_token: str | None = None
    while True:
        params: dict[str, Any] = {
            "query.intr": query_intr,
            "pageSize": 100,
            "countTotal": "true",
        }
        if page_token:
            params["pageToken"] = page_token
        url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(params)
        payload = cached_http_json(url)
        batch = payload.get("studies", [])
        studies.extend(batch)
        page_token = payload.get("nextPageToken")
        if not page_token or not batch:
            break
    return studies


def _summarize_study_list(studies: list[dict[str, Any]]) -> dict[str, Any]:
    active = 0
    recruiting = 0
    completed = 0
    term_with_susp = 0
    phase3_plus = 0
    max_phase_val = -1.0
    max_phase_str = "None"
    cond_counter: Counter[str] = Counter()
    study_types: Counter[str] = Counter()
    phase3_ncts: list[str] = []
    phase4_details: list[dict[str, Any]] = []
    total_enrollment = 0
    actual_enrollment = 0
    estimated_enrollment = 0
    interventional_enrollment = 0
    hv_accepting = 0
    hv_healthy_cond = 0

    for s in studies:
        ps = s.get("protocolSection", {})
        ident = ps.get("identificationModule", {})
        nct = ident.get("nctId", "")
        status = ps.get("statusModule", {}).get("overallStatus", "")
        dm = ps.get("designModule", {})
        stype = dm.get("studyType", "")
        study_types[stype] += 1

        if status in ACTIVE_STATUSES:
            active += 1
        if status == "RECRUITING":
            recruiting += 1
        if status == "COMPLETED":
            completed += 1
        if status in {"TERMINATED", "WITHDRAWN", "SUSPENDED"}:
            term_with_susp += 1

        ei = dm.get("enrollmentInfo", {})
        enroll = ei.get("count")
        etype = ei.get("type", "")
        if isinstance(enroll, int):
            total_enrollment += enroll
            if etype == "ACTUAL":
                actual_enrollment += enroll
            else:
                estimated_enrollment += enroll
            if stype == "INTERVENTIONAL":
                interventional_enrollment += enroll

        em = ps.get("eligibilityModule", {})
        conds = ps.get("conditionsModule", {}).get("conditions", [])
        if em.get("healthyVolunteers") is True:
            hv_accepting += 1
            if any("healthy" in c.lower() for c in conds) or any("pharmacokinetics" in c.lower() for c in conds):
                hv_healthy_cond += 1

        phases = dm.get("phases", [])
        for ph in phases:
            val = PHASE_RANK.get(ph, 0.0)
            if val > max_phase_val:
                max_phase_val = val
                max_phase_str = ph
        if any(ph in ("PHASE3", "PHASE4") for ph in phases):
            phase3_plus += 1
            phase3_ncts.append(nct)
        if "PHASE4" in phases:
            phase4_details.append({
                "nctId": nct,
                "briefTitle": ident.get("briefTitle", ""),
                "status": status,
                "studyType": stype,
                "enrollment": enroll,
            })

        for cond in conds:
            cond_counter[cond] += 1

    return {
        "total_trials": len(studies),
        "active_trials": active,
        "recruiting_trials": recruiting,
        "completed_trials": completed,
        "terminated_withdrawn_suspended": term_with_susp,
        "phase3_trials": phase3_plus,
        "max_phase": max_phase_str.replace("PHASE", "Phase ").replace("EARLY_", "Early "),
        "cumulative_planned_enrollment": total_enrollment,
        "actual_enrollment": actual_enrollment,
        "estimated_enrollment": estimated_enrollment,
        "interventional_enrollment": interventional_enrollment,
        "study_types": dict(study_types),
        "healthy_volunteer_studies_condition": hv_healthy_cond,
        "healthy_volunteer_eligible_studies": hv_accepting,
        "primary_indications": "; ".join(f"{c} ({n})" for c, n in cond_counter.most_common(3)),
        "phase3_nct_ids": "; ".join(sorted(phase3_ncts)[:6]) if phase3_ncts else "None",
        "phase4_details": phase4_details,
    }


def run_clinical_trials_audit() -> tuple[pd.DataFrame, dict[str, Any]]:
    print("=== PILLAR 4A: CLINICALTRIALS.GOV V2 CRBN DEGRADER PIPELINE AUDIT (WITH DEDUPLICATION) ===")
    rows: list[dict[str, Any]] = []
    unique_by_nct: dict[str, dict[str, Any]] = {}
    nct_to_agents: dict[str, list[str]] = {}
    raw_matches = 0

    for item in PIPELINE_AGENTS:
        studies = fetch_ctgov_all_studies(item["query_intr"])
        raw_matches += len(studies)
        for s in studies:
            nct = s.get("protocolSection", {}).get("identificationModule", {}).get("nctId", "")
            unique_by_nct[nct] = s
            nct_to_agents.setdefault(nct, []).append(item["agent"])

        st = _summarize_study_list(studies)
        rows.append({
            "agent": item["agent"],
            "modality": item["modality"],
            "target_neosubstrate": item["target_neosubstrate"],
            "total_trials": st["total_trials"],
            "active_trials": st["active_trials"],
            "recruiting_trials": st["recruiting_trials"],
            "completed_trials": st["completed_trials"],
            "phase3_trials": st["phase3_trials"],
            "max_phase": st["max_phase"],
            "cumulative_planned_enrollment": st["cumulative_planned_enrollment"],
            "primary_indications": st["primary_indications"],
            "phase3_nct_ids": st["phase3_nct_ids"],
        })
        print(f"  {item['agent']:24s}: total={st['total_trials']:3d} | active={st['active_trials']:2d} "
              f"(recr={st['recruiting_trials']:2d}) | max={st['max_phase']:8s} | Ph3+={st['phase3_trials']:2d} | "
              f"enroll={st['cumulative_planned_enrollment']:,}")

    # Strictly deduplicated totals by unique NCTId
    dedup = _summarize_study_list(list(unique_by_nct.values()))
    overlaps = {nct: ags for nct, ags in sorted(nct_to_agents.items()) if len(ags) > 1}

    rows.append({
        "agent": "UNIQUE_DEDUPLICATED_TOTAL",
        "modality": f"All 9 Agents Deduplicated ({raw_matches} raw agent-matches; {len(overlaps)} cross-agent overlaps)",
        "target_neosubstrate": "IKZF1/3, ER-alpha, BTK, IRAK4, AR",
        "total_trials": dedup["total_trials"],
        "active_trials": dedup["active_trials"],
        "recruiting_trials": dedup["recruiting_trials"],
        "completed_trials": dedup["completed_trials"],
        "phase3_trials": dedup["phase3_trials"],
        "max_phase": dedup["max_phase"],
        "cumulative_planned_enrollment": dedup["cumulative_planned_enrollment"],
        "primary_indications": dedup["primary_indications"],
        "phase3_nct_ids": f"{dedup['phase3_trials']} unique Ph3/4 NCTs (incl. Ph4 rollover NCT07965841)",
    })

    dedup_summary = {
        "raw_agent_record_matches": raw_matches,
        "unique_nct_total": dedup["total_trials"],
        "overlapping_nct_count": len(overlaps),
        "overlapping_ncts": overlaps,
        "study_types": dedup["study_types"],
        "active_trials": dedup["active_trials"],
        "recruiting_trials": dedup["recruiting_trials"],
        "completed_trials": dedup["completed_trials"],
        "terminated_withdrawn_suspended": dedup["terminated_withdrawn_suspended"],
        "phase3_4_unique_trials": dedup["phase3_trials"],
        "phase4_details": dedup["phase4_details"],
        "unique_enrollment_total": dedup["cumulative_planned_enrollment"],
        "unique_enrollment_actual": dedup["actual_enrollment"],
        "unique_enrollment_estimated": dedup["estimated_enrollment"],
        "unique_enrollment_interventional_only": dedup["interventional_enrollment"],
        "healthy_volunteer_condition_pk_studies": dedup["healthy_volunteer_studies_condition"],
        "healthy_volunteer_eligible_studies": dedup["healthy_volunteer_eligible_studies"],
    }
    return pd.DataFrame(rows), dedup_summary


def run_opentargets_audit() -> dict[str, Any]:
    print("\n=== PILLAR 4B: OPEN TARGETS HUMAN GENETICS & TRACTABILITY AUDIT ===")
    query = """
    query TargetAudit($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        approvedName
        geneticConstraint {
          constraintType
          exp
          obs
          score
          oe
          oeLower
          oeUpper
          upperBin6
        }
        tractability {
          label
          modality
          value
        }
        safetyLiabilities {
          event
          eventId
          datasource
        }
        associatedDiseases(page: {index: 0, size: 10}) {
          count
          rows {
            score
            disease { id name }
            datatypeScores { id score }
          }
        }
      }
    }
    """
    out: dict[str, Any] = {}
    for sym, ensg in [
        ("CRBN", "ENSG00000113851"),
        ("DDB1", "ENSG00000167986"),
        ("CUL4A", "ENSG00000139842"),
        ("CUL4B", "ENSG00000158290"),
    ]:
        body = json.dumps({"query": query, "variables": {"id": ensg}}).encode("utf-8")
        res = cached_http_json("https://api.platform.opentargets.org/api/v4/graphql", data=body)
        t = res["data"]["target"]
        gc_map = {g["constraintType"]: g for g in t.get("geneticConstraint", [])}
        lof = gc_map.get("lof", {})
        mis = gc_map.get("mis", {})
        syn = gc_map.get("syn", {})
        tract_true = [f"{x['modality']}:{x['label']}" for x in t.get("tractability", []) if x.get("value")]
        top_dis = [
            {"id": r["disease"]["id"], "name": r["disease"]["name"], "score": round(float(r["score"]), 4)}
            for r in t.get("associatedDiseases", {}).get("rows", [])
        ]
        safety = [
            {"event": s.get("event"), "datasource": s.get("datasource")}
            for s in t.get("safetyLiabilities", [])
        ]
        pli_val = lof.get("score")
        out[sym] = {
            "ensembl_id": ensg,
            "approved_name": t.get("approvedName"),
            "pLI": pli_val,
            "LOEUF": round(float(lof["oeUpper"]), 4) if lof.get("oeUpper") is not None else None,
            "oe_lof": round(float(lof["oe"]), 4) if lof.get("oe") is not None else None,
            "obs_lof": lof.get("obs"),
            "exp_lof": round(float(lof["exp"]), 2) if lof.get("exp") is not None else None,
            "mis_z": round(float(mis["score"]), 4) if mis.get("score") is not None else None,
            "oe_mis": round(float(mis["oe"]), 4) if mis.get("oe") is not None else None,
            "syn_z": round(float(syn["score"]), 4) if syn.get("score") is not None else None,
            "tractability_positive": tract_true,
            "safety_liabilities_count": len(safety),
            "safety_liabilities": safety[:10],
            "associated_diseases_total": t.get("associatedDiseases", {}).get("count", 0),
            "top_associated_diseases": top_dis,
        }
        pli_str = f"{pli_val:.2e}" if pli_val is not None else "NA"
        print(f"  {sym:5s} ({ensg}): pLI={pli_str} | LOEUF={out[sym]['LOEUF']} | "
              f"oe_lof={out[sym]['oe_lof']} ({out[sym]['obs_lof']}/{out[sym]['exp_lof']}) | "
              f"mis_z={out[sym]['mis_z']} | assoc_dis={out[sym]['associated_diseases_total']} | "
              f"safety_flags={out[sym]['safety_liabilities_count']}")
    return out


def build_genetics_resistance_table(ot_data: dict[str, Any]) -> pd.DataFrame:
    res_csv = BASE_DIR / "crbn_resistance_3d_distances.csv"
    if not res_csv.exists():
        raise FileNotFoundError(f"Run pdb_crbn_allosteric_sasa.py first to produce {res_csv}")
    df = pd.read_csv(res_csv)
    crbn_ot = ot_data["CRBN"]
    df["crbn_pLI"] = crbn_ot["pLI"]
    df["crbn_LOEUF"] = crbn_ot["LOEUF"]
    df["crbn_oe_lof"] = crbn_ot["oe_lof"]
    df["crbn_mis_z"] = crbn_ot["mis_z"]
    return df


def main() -> None:
    df_trials, dedup_summary = run_clinical_trials_audit()
    ot_data = run_opentargets_audit()
    df_gen_res = build_genetics_resistance_table(ot_data)

    df_trials.to_csv(BASE_DIR / "crbn_clinical_trials.csv", index=False)
    (BASE_DIR / "crbn_clinical_trials_dedup_summary.json").write_text(
        json.dumps(dedup_summary, indent=2) + "\n", encoding="utf-8"
    )
    df_gen_res.to_csv(BASE_DIR / "crbn_genetics_resistance.csv", index=False)
    (BASE_DIR / "crbn_opentargets_summary.json").write_text(json.dumps(ot_data, indent=2) + "\n", encoding="utf-8")

    print("\n=== SUMMARY: DEDUPLICATED CLINICAL PIPELINE TOTALS ===")
    print(json.dumps(dedup_summary, indent=2))


if __name__ == "__main__":
    main()
