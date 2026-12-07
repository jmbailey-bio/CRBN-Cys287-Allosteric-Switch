#!/usr/bin/env python3
"""Pillar 3: Real-World Clinical Pharmacovigilance, MM-Stratified Disproportionality,
Co-Medication DDI Audit, and Live FDA Prescribing Label Audit for CRBN-Targeting IMiDs.

Queries live OpenFDA FAERS (https://api.fda.gov/drug/event.json) and FDA Labels
(https://api.fda.gov/drug/label.json) with strict error semantics:
  - HTTP 404 with error.code == "NOT_FOUND" and "no matches found" -> 0
  - HTTP 404 with ENDPOINT_NOT_FOUND or any malformed / non-empty error -> RuntimeError

Key methodological safeguards:
  - Strictly venous-specific MedDRA PT composite (Venous_Thromboembolism_VTE) excluding
    generic THROMBOSIS/EMBOLISM tokens that bleed arterial thrombosis reports (verified 0 hits
    on arterial thrombosis report 10241807).
  - Transparent labeling of Second_Primary_Malignancy_Composite (spontaneous reporting cannot
    independently adjudicate primary vs. secondary etiology).
  - Specific co-occurrence parser verifying dexamethasone + VTE/thromboembolism warning linkage
    in FDA prescribing labels.

Outputs:
  - faers_crbn_results.csv
  - faers_crbn_ddi_audit.csv
  - faers_crbn_label_audit.csv
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import random
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

try:
    import certifi
except ImportError:
    certifi = None

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "openfda"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
USER_AGENT = "CRBN-Cys287-Allosteric-Switch/1.1"
MIN_INTERVAL_S = 1.15
_LAST_REQ_TS = 0.0

DRUGS: list[dict[str, str]] = [
    {"drug": "LENALIDOMIDE", "drug_class": "CRBN IMiD"},
    {"drug": "POMALIDOMIDE", "drug_class": "CRBN IMiD"},
    {"drug": "THALIDOMIDE", "drug_class": "CRBN IMiD"},
    {"drug": "BORTEZOMIB", "drug_class": "MM Non-CRBN Comparator (PI)"},
    {"drug": "DARATUMUMAB", "drug_class": "MM Non-CRBN Comparator (Anti-CD38)"},
    {"drug": "CARFILZOMIB", "drug_class": "MM Non-CRBN Comparator (PI)"},
]

MM_FILTER = 'patient.drug.drugindication:("PLASMA CELL MYELOMA" OR "MULTIPLE MYELOMA")'

AE_CLUSTERS: dict[str, list[str]] = {
    "Neutropenia_Febrile_Neutropenia": [
        "NEUTROPENIA", "FEBRILE NEUTROPENIA", "NEUTROPHIL COUNT DECREASED", "AGRANULOCYTOSIS",
    ],
    "Thrombocytopenia_Anemia_Pancytopenia": [
        "THROMBOCYTOPENIA", "PLATELET COUNT DECREASED", "ANAEMIA", "ANEMIA",
        "PANCYTOPENIA", "BONE MARROW FAILURE",
    ],
    "Venous_Thromboembolism_VTE": [
        "Deep vein thrombosis", "Pulmonary embolism", "Venous thrombosis",
        "Venous thrombosis limb", "Embolism venous", "Portal vein thrombosis",
        "Jugular vein thrombosis", "Subclavian vein thrombosis",
        "Superficial vein thrombosis", "Cerebral venous thrombosis",
        "Mesenteric vein thrombosis", "Thrombophlebitis",
    ],
    "Second_Primary_Malignancy_Composite": [
        "ACUTE MYELOID LEUKAEMIA", "MYELODYSPLASTIC SYNDROME", "SECOND PRIMARY MALIGNANCY",
        "BASAL CELL CARCINOMA", "SQUAMOUS CELL CARCINOMA", "ACUTE LYMPHOCYTIC LEUKAEMIA",
        "TREATMENT RELATED SECONDARY MALIGNANCY",
    ],
    "Peripheral_Neuropathy": [
        "NEUROPATHY PERIPHERAL", "PERIPHERAL SENSORY NEUROPATHY",
        "PERIPHERAL MOTOR NEUROPATHY", "POLYNEUROPATHY", "PARAESTHESIA",
    ],
    "Severe_Cutaneous_SCAR": [
        "STEVENS-JOHNSON SYNDROME", "TOXIC EPIDERMAL NECROLYSIS",
        "DRUG REACTION WITH EOSINOPHILIA AND SYSTEMIC SYMPTOMS",
        "ACUTE GENERALISED EXANTHEMATOUS PUSTULOSIS",
    ],
    "Embryofetal_Teratogenicity": [
        "CONGENITAL ANOMALY", "FOETAL EXPOSURE DURING PREGNANCY",
        "MATERNAL EXPOSURE DURING PREGNANCY", "TERATOGENICITY",
        "PHOCOMELIA", "CONGENITAL LIMB DEFECT", "ABORTION SPONTANEOUS", "FOETAL DEATH",
    ],
    "Tumor_Flare_and_Pneumonitis": [
        "TUMOUR FLARE", "TUMOUR LYSIS SYNDROME", "PNEUMONITIS", "INTERSTITIAL LUNG DISEASE",
    ],
}

DDI_EXTRA_AES: dict[str, list[str]] = {
    "Severe_Infection_Sepsis": [
        "SEPSIS", "SEPTIC SHOCK", "PNEUMONIA", "BACTERAEMIA", "OPPORTUNISTIC INFECTION",
    ],
}


def _ssl_context() -> ssl.SSLContext:
    if certifi is not None:
        return ssl.create_default_context(cafile=certifi.where())
    return ssl.create_default_context()


def _cache_paths(url: str) -> list[Path]:
    key = hashlib.sha256(url.encode("utf-8")).hexdigest()
    paths = [CACHE_DIR / f"{key}.json"]
    env_cache = os.environ.get("BIO_API_CACHE_DIR")
    if env_cache:
        paths.append(Path(env_cache) / "openfda_crbn" / f"{key}.json")
    return paths


def fetch_openfda_json(url: str, retries: int = 6) -> dict[str, Any]:
    """Fetch OpenFDA JSON with strict NOT_FOUND->0 vs ENDPOINT_NOT_FOUND->RuntimeError."""
    global _LAST_REQ_TS
    cpaths = _cache_paths(url)
    for cp in cpaths:
        if cp.exists() and cp.stat().st_size > 0:
            return json.loads(cp.read_text(encoding="utf-8"))

    for attempt in range(retries + 1):
        elapsed = time.time() - _LAST_REQ_TS
        if elapsed < MIN_INTERVAL_S:
            time.sleep(MIN_INTERVAL_S - elapsed)
        _LAST_REQ_TS = time.time()

        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=35, context=_ssl_context()) as resp:
                raw = resp.read().decode("utf-8")
                payload = json.loads(raw)
                if not isinstance(payload, dict) or "error" in payload:
                    raise RuntimeError(f"OpenFDA API returned error payload for {url}: {payload}")
                if "meta" not in payload:
                    raise RuntimeError(f"OpenFDA response missing meta block for {url}")
                for cp in cpaths:
                    cp.parent.mkdir(parents=True, exist_ok=True)
                    cp.write_text(json.dumps(payload), encoding="utf-8")
                return payload
        except urllib.error.HTTPError as exc:
            err_body = exc.read().decode("utf-8", errors="replace")
            if exc.code == 404:
                try:
                    parsed = json.loads(err_body)
                    err_obj = parsed.get("error", {}) if isinstance(parsed, dict) else {}
                    code_str = str(err_obj.get("code", "")).upper()
                    msg_str = str(err_obj.get("message", ""))
                except Exception as parse_exc:
                    raise RuntimeError(f"OpenFDA HTTP 404 unparseable body for {url}: {err_body[:250]}") from parse_exc
                if code_str == "NOT_FOUND" and "no matches found" in msg_str.lower():
                    empty = {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                    for cp in cpaths:
                        cp.parent.mkdir(parents=True, exist_ok=True)
                        cp.write_text(json.dumps(empty), encoding="utf-8")
                    return empty
                raise RuntimeError(f"OpenFDA HTTP 404 fatal error ({code_str}): {msg_str} [{url}]") from exc
            if exc.code in (429, 500, 502, 503, 504) and attempt < retries:
                delay = min(3.0 * (2.0 ** attempt) + random.uniform(0.5, 1.5), 65.0)
                time.sleep(delay)
                continue
            raise RuntimeError(f"OpenFDA HTTP {exc.code} for {url}: {err_body[:300]}") from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt < retries:
                time.sleep(min(2.0 ** attempt + random.uniform(0.3, 0.8), 30.0))
                continue
            raise RuntimeError(f"OpenFDA network failure for {url}: {exc}") from exc

    raise RuntimeError(f"Exhausted OpenFDA retries for {url}")


def faers_total(search: str) -> int:
    url = "https://api.fda.gov/drug/event.json?" + urllib.parse.urlencode({"search": search, "limit": 1})
    payload = fetch_openfda_json(url)
    return int(payload["meta"]["results"]["total"])


def reaction_clause(pts: list[str], exact: bool = False) -> str:
    joined = " OR ".join(f'"{pt}"' for pt in pts)
    field = "patient.reaction.reactionmeddrapt.exact" if exact else "patient.reaction.reactionmeddrapt"
    return f"{field}:({joined})"


def is_exact_ae(ae_name: str) -> bool:
    return ae_name == "Venous_Thromboembolism_VTE"


def drug_clause(name: str) -> str:
    return f'patient.drug.openfda.generic_name:"{name}"'


def compute_2x2_stats(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    if min(a, b, c, d) < 0:
        raise RuntimeError(f"Invalid negative contingency cell: a={a}, b={b}, c={c}, d={d}")
    rate_exp = 100.0 * a / (a + b) if (a + b) > 0 else np.nan
    rate_bg = 100.0 * c / (c + d) if (c + d) > 0 else np.nan

    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)

    ror = (aa * dd) / (bb * cc)
    se_ln_ror = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.96 * se_ln_ror)
    ci_hi = math.exp(math.log(ror) + 1.96 * se_ln_ror)
    prr = (aa / (aa + bb)) / (cc / (cc + dd))
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")

    return {
        "rate_pct": round(rate_exp, 5),
        "comparator_rate_pct": round(rate_bg, 5),
        "ROR": round(ror, 5),
        "CI95_lo": round(ci_lo, 5),
        "CI95_hi": round(ci_hi, 5),
        "PRR": round(prr, 5),
        "fisher_p": float(pval),
    }


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    ranked = np.asarray(pvals, dtype=np.float64)[order]
    q = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return [float(x) for x in out]


def run_faers_main_and_mm() -> pd.DataFrame:
    print("=== PILLAR 3A: GLOBAL & MM-STRATIFIED FAERS (STRICTLY VENOUS VTE) ===")
    # Negative-control checks: confirm arterial control 10241807 and unlisted phrase-leak 10037941 return 0
    rc_vte = reaction_clause(AE_CLUSTERS["Venous_Thromboembolism_VTE"], exact=True)
    art_bleed = faers_total(f"({rc_vte}) AND safetyreportid:10241807")
    assert art_bleed == 0, f"Venous VTE filter unexpectedly captured arterial thrombosis report 10241807 ({art_bleed})"
    sup_bleed = faers_total(f"({rc_vte}) AND safetyreportid:10037941")
    assert sup_bleed == 0, f"Venous VTE exact filter unexpectedly captured unlisted phrase report 10037941 ({sup_bleed})"
    print("  Verified exact venous VTE filter excludes arterial 10241807 (0) & unlisted 10037941 (0).")

    n_global = faers_total("_exists_:safetyreportid")
    n_mm_all = faers_total(MM_FILTER)
    assert n_global > 1_000_000, f"Global FAERS denominator unexpectedly low: {n_global}"
    assert n_mm_all > 100_000, f"MM FAERS denominator unexpectedly low: {n_mm_all}"
    print(f"  Global FAERS N = {n_global:,} | Strictly MM-Stratified FAERS N = {n_mm_all:,}")

    bg_ae: dict[tuple[str, str], int] = {}
    for ae_name, pts in AE_CLUSTERS.items():
        rc = reaction_clause(pts, exact=is_exact_ae(ae_name))
        bg_ae[("Global", ae_name)] = faers_total(rc)
        bg_ae[("MM_Stratified", ae_name)] = faers_total(f"({MM_FILTER}) AND ({rc})")

    rows: list[dict[str, Any]] = []
    for dinfo in DRUGS:
        dr = dinfo["drug"]
        dcls = dinfo["drug_class"]
        dc = drug_clause(dr)

        n_dr_global = faers_total(dc)
        n_dr_mm = faers_total(f"({dc}) AND ({MM_FILTER})")
        assert n_dr_global > 0 and n_dr_mm > 0, f"Zero denominator for {dr}: global={n_dr_global}, mm={n_dr_mm}"
        print(f"  {dr:14s}: Global N={n_dr_global:,} | MM N={n_dr_mm:,}")

        for stratum, n_tot_bg, n_dr, extra_q in [
            ("Global", n_global, n_dr_global, ""),
            ("MM_Stratified", n_mm_all, n_dr_mm, f" AND ({MM_FILTER})"),
        ]:
            for ae_name, pts in AE_CLUSTERS.items():
                rc = reaction_clause(pts, exact=is_exact_ae(ae_name))
                a = faers_total(f"({dc}){extra_q} AND ({rc})")
                b = n_dr - a
                bg_e = bg_ae[(stratum, ae_name)]
                c = bg_e - a
                d = (n_tot_bg - n_dr) - c
                stats = compute_2x2_stats(a, b, c, d)
                rows.append({
                    "stratum": stratum,
                    "drug": dr,
                    "drug_class": dcls,
                    "ae_category": ae_name,
                    "a_drug_ae": a,
                    "n_drug_total": n_dr,
                    "c_bg_ae": c,
                    "n_bg_total": n_tot_bg - n_dr,
                    **stats,
                })

    df = pd.DataFrame(rows)
    df["bh_fdr_q"] = np.nan
    for st in ("Global", "MM_Stratified"):
        mask = df["stratum"] == st
        df.loc[mask, "bh_fdr_q"] = bh_fdr(df.loc[mask, "fisher_p"].tolist())
    return df


def run_ddi_and_head_to_head() -> pd.DataFrame:
    print("\n=== PILLAR 3B: MM-STRATIFIED CO-MEDICATION DDI & DISJOINT HEAD-TO-HEAD AUDIT ===")
    all_aes = {**AE_CLUSTERS, **DDI_EXTRA_AES}
    dex_c = drug_clause("DEXAMETHASONE")
    any_imid_c = 'patient.drug.openfda.generic_name:("LENALIDOMIDE" OR "POMALIDOMIDE" OR "THALIDOMIDE")'

    rows: list[dict[str, Any]] = []

    def compare_cohorts(
        analysis_group: str,
        label: str,
        exp_label: str,
        ref_label: str,
        exp_query: str,
        ref_query: str,
        ae_list: list[str],
    ) -> None:
        n_exp = faers_total(exp_query)
        n_ref = faers_total(ref_query)
        assert n_exp > 0 and n_ref > 0, f"Zero cohort in {label}: exp={n_exp}, ref={n_ref}"
        for ae_name in ae_list:
            rc = reaction_clause(all_aes[ae_name], exact=is_exact_ae(ae_name))
            a = faers_total(f"({exp_query}) AND ({rc})")
            b = n_exp - a
            c = faers_total(f"({ref_query}) AND ({rc})")
            d = n_ref - c
            stats = compute_2x2_stats(a, b, c, d)
            rows.append({
                "analysis_group": analysis_group,
                "comparison": label,
                "exposed_cohort": exp_label,
                "reference_cohort": ref_label,
                "ae_category": ae_name,
                "a_exposed_ae": a,
                "n_exposed": n_exp,
                "c_ref_ae": c,
                "n_ref": n_ref,
                **stats,
            })
            print(f"  [{analysis_group}] {label} | {ae_name}: "
                  f"{stats['rate_pct']:.2f}% ({a}/{n_exp}) vs {stats['comparator_rate_pct']:.2f}% ({c}/{n_ref}) "
                  f"-> OR={stats['ROR']:.2f} ({stats['CI95_lo']:.2f}-{stats['CI95_hi']:.2f}), p={stats['fisher_p']:.2e}")

    # 1. IMiD + Dexamethasone vs IMiD without Dexamethasone (strictly within MM)
    ddi_aes = ["Venous_Thromboembolism_VTE", "Severe_Infection_Sepsis"]
    for dr_label, dr_q in [
        ("Any IMiD", any_imid_c),
        ("Lenalidomide", drug_clause("LENALIDOMIDE")),
        ("Pomalidomide", drug_clause("POMALIDOMIDE")),
        ("Thalidomide", drug_clause("THALIDOMIDE")),
    ]:
        compare_cohorts(
            "Dexamethasone_DDI_MM",
            f"{dr_label} + Dex vs {dr_label} (no Dex)",
            f"{dr_label} + Dexamethasone (MM)",
            f"{dr_label} without Dexamethasone (MM)",
            f"({MM_FILTER}) AND ({dr_q}) AND ({dex_c})",
            f"({MM_FILTER}) AND ({dr_q}) AND NOT ({dex_c})",
            ddi_aes,
        )

    # 2. Strictly Disjoint Head-to-Head IMiD Comparisons within MM
    len_only = f'({MM_FILTER}) AND ({drug_clause("LENALIDOMIDE")}) AND NOT ({drug_clause("POMALIDOMIDE")}) AND NOT ({drug_clause("THALIDOMIDE")})'
    pom_only = f'({MM_FILTER}) AND ({drug_clause("POMALIDOMIDE")}) AND NOT ({drug_clause("LENALIDOMIDE")}) AND NOT ({drug_clause("THALIDOMIDE")})'
    thal_only = f'({MM_FILTER}) AND ({drug_clause("THALIDOMIDE")}) AND NOT ({drug_clause("LENALIDOMIDE")}) AND NOT ({drug_clause("POMALIDOMIDE")})'

    h2h_aes = [
        "Peripheral_Neuropathy",
        "Neutropenia_Febrile_Neutropenia",
        "Venous_Thromboembolism_VTE",
        "Second_Primary_Malignancy_Composite",
        "Severe_Cutaneous_SCAR",
    ]
    compare_cohorts("Head_to_Head_IMiD_MM", "Thalidomide vs Lenalidomide (Disjoint MM)",
                    "Thalidomide-only IMiD (MM)", "Lenalidomide-only IMiD (MM)", thal_only, len_only, h2h_aes)
    compare_cohorts("Head_to_Head_IMiD_MM", "Pomalidomide vs Lenalidomide (Disjoint MM)",
                    "Pomalidomide-only IMiD (MM)", "Lenalidomide-only IMiD (MM)", pom_only, len_only, h2h_aes)
    compare_cohorts("Head_to_Head_IMiD_MM", "Thalidomide vs Pomalidomide (Disjoint MM)",
                    "Thalidomide-only IMiD (MM)", "Pomalidomide-only IMiD (MM)", thal_only, pom_only, h2h_aes)

    # 3. Disjoint Class Comparison: Any IMiD (excl. Bortezomib) vs Bortezomib (excl. IMiDs) within MM
    imid_no_bort = f'({MM_FILTER}) AND ({any_imid_c}) AND NOT ({drug_clause("BORTEZOMIB")})'
    bort_no_imid = f'({MM_FILTER}) AND ({drug_clause("BORTEZOMIB")}) AND NOT ({any_imid_c})'
    compare_cohorts(
        "Class_Disjoint_MM",
        "Any IMiD (no Bort) vs Bortezomib (no IMiD)",
        "CRBN IMiD without Bortezomib (MM)",
        "Bortezomib without CRBN IMiD (MM)",
        imid_no_bort,
        bort_no_imid,
        ["Venous_Thromboembolism_VTE", "Second_Primary_Malignancy_Composite",
         "Neutropenia_Febrile_Neutropenia", "Peripheral_Neuropathy"],
    )

    df_ddi = pd.DataFrame(rows)
    df_ddi["bh_fdr_q"] = bh_fdr(df_ddi["fisher_p"].tolist())
    return df_ddi


def _has_dex_vte_cooccurrence(text: str) -> bool:
    """Verify co-occurrence of dexamethasone and VTE/thrombosis within the same sentence or 220-char window."""
    lower = text.lower()
    for m in re.finditer(r"dexamethasone", lower):
        win = lower[max(0, m.start() - 220): min(len(lower), m.end() + 220)]
        if any(tok in win for tok in ("thromboembol", "deep vein thrombosis", "pulmonary embolism", "venous thrombosis", "dvt", "thrombotic")):
            return True
    return False


def run_fda_label_audit() -> pd.DataFrame:
    print("\n=== PILLAR 3C: LIVE FDA PRESCRIBING LABEL AUDIT ===")
    rows: list[dict[str, Any]] = []
    for brand, generic in [("REVLIMID", "LENALIDOMIDE"), ("POMALYST", "POMALIDOMIDE"), ("THALOMID", "THALIDOMIDE")]:
        url = "https://api.fda.gov/drug/label.json?" + urllib.parse.urlencode({
            "search": f'openfda.brand_name:"{brand}"',
            "limit": 10,
        })
        payload = fetch_openfda_json(url)
        results = payload.get("results", [])
        if not results:
            raise RuntimeError(f"No FDA label found for {brand}")
        results.sort(key=lambda r: str(r.get("effective_time", "")), reverse=True)
        rec = results[0]
        boxed = " ".join(rec.get("boxed_warning", [])).replace("\n", " ").strip()
        wp = " ".join(rec.get("warnings_and_cautions", [])).replace("\n", " ").strip()
        ddi = " ".join(rec.get("drug_interactions", [])).replace("\n", " ").strip()
        eff = str(rec.get("effective_time", ""))
        eff_fmt = f"{eff[:4]}-{eff[4:6]}-{eff[6:8]}" if len(eff) == 8 else eff

        full_text = f"{boxed} {wp} {ddi}".lower()
        dex_vte_linked = _has_dex_vte_cooccurrence(f"{boxed} {wp} {ddi}")
        rows.append({
            "brand_name": brand,
            "generic_name": generic,
            "set_id": rec.get("set_id", ""),
            "effective_date": eff_fmt,
            "boxed_embryofetal": "embryo-fetal" in boxed.lower() or "pregnancy" in boxed.lower(),
            "boxed_hematologic": "hematologic" in boxed.lower() or "neutropenia" in boxed.lower(),
            "boxed_vte_thromboembolism": "thromboembolism" in boxed.lower(),
            "rems_program_required": "rems" in full_text,
            "wp_second_primary_malignancy": "second primary" in wp.lower(),
            "wp_peripheral_neuropathy": "peripheral neuropathy" in wp.lower(),
            "wp_scar_sjs_ten_dress": ("stevens-johnson" in wp.lower() or "toxic epidermal" in wp.lower()),
            "wp_tumor_flare_or_lysis": ("tumor flare" in wp.lower() or "tumor lysis" in wp.lower()),
            "ddi_dexamethasone_vte_noted": dex_vte_linked,
            "boxed_warning_excerpt": boxed[:380],
            "warnings_precautions_excerpt": wp[:380],
            "drug_interactions_excerpt": ddi[:380],
        })
        print(f"  {brand} ({generic}) | effective={eff_fmt} | set_id={rec.get('set_id')} | "
              f"Boxed(EF={rows[-1]['boxed_embryofetal']}, Hem={rows[-1]['boxed_hematologic']}, VTE={rows[-1]['boxed_vte_thromboembolism']}) | "
              f"Dex-VTE co-occur={dex_vte_linked}")
    return pd.DataFrame(rows)


def main() -> None:
    df_faers = run_faers_main_and_mm()
    df_ddi = run_ddi_and_head_to_head()
    df_labels = run_fda_label_audit()

    df_faers.to_csv(BASE_DIR / "faers_crbn_results.csv", index=False)
    df_ddi.to_csv(BASE_DIR / "faers_crbn_ddi_audit.csv", index=False)
    df_labels.to_csv(BASE_DIR / "faers_crbn_label_audit.csv", index=False)

    print("\n=== SUMMARY: MM-STRATIFIED ROR TABLE (ALL 6 DRUGS x 8 AEs) ===")
    mm = df_faers[df_faers["stratum"] == "MM_Stratified"]
    piv = mm.pivot(index="ae_category", columns="drug", values="ROR")
    print(piv[["LENALIDOMIDE", "POMALIDOMIDE", "THALIDOMIDE", "BORTEZOMIB", "DARATUMUMAB", "CARFILZOMIB"]].to_string())


if __name__ == "__main__":
    main()
