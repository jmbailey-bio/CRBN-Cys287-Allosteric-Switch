#!/usr/bin/env python3
"""Compile CRBN_Cys287_Allosteric_Switch_Preprint.md + 4 print-legible 300-DPI figures
into a publication-typeset PDF via headless Google Chrome / Chromium.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "CRBN_Cys287_Allosteric_Switch_Preprint.md"
PDF_PATH = BASE_DIR / "CRBN_Cys287_Allosteric_Switch_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_CRBN_Cys287_SignSwitch_Structural_Forensics.png": (
        "Figure 1. Atomic-Resolution Forensics of the Bidirectional CRBN Cys287 Allosteric Switch Across 11 RCSB PDB Structures. "
        "(A) Vectorized 160-point Fibonacci-sphere Shrake–Rupley SASA (probe 1.4 Å, Bondi radii; 960-point convergence deltas 0.11–6.71 Å² across all 6 audited 9SFM/38MG area metrics, 0.15 pp burial shift) "
        "comparing apo-stripped (solid) vs. holo (hatched; equals apo when no allosteric ligand is present) Cys287 total SASA and Cys287 Sγ atom SASA "
        "(black diamonds) across four OPEN structures (38MG, 38MJ, 8CVP, 8D7X: 74.99–96.22 Å² apo; Sγ 12.06 Å² in rotamer-shifted 8D7X and "
        "37.80–66.75 Å² in 8CVP/38MG/38MJ; dual-endpoint covalent C01 bond 1.767–1.818 Å in 38MG/38MJ) versus seven CLOSED structures "
        "(9SFM, 9OTY, 9OUL, 9OUK, 9V0C, 9V09, 8D7U: 10.05–38.53 Å²; Sγ 7.24–14.48 Å²), quantifying the 1.95–9.57× (mean 3.80×) state-dependent collapse. "
        "(B) Mirrored per-residue ΔSASA contact map (≤4.5 Å, 29 residues total) contrasting open-trap VVD-105917 (red, left) and closure-agonist "
        "SB-405483 (blue/teal, right), partitioning 11 shared anchors (L261, W264, D265, L268, R283, C287, L288, P289, M315, C318, P424), "
        "4 open-trap-exclusive contacts (LON Q260; TBD K324, L422, L423), and 14 closure-exclusive contacts zipping sensor-loop residues L342–P345 (teal) onto LON. "
        "(C) Kabsch LON-aligned conformational kinematics (217-residue LON core; 78-residue TBD core) separating OPEN (hinge 124.95–129.43°, "
        "TBD RMSD 0.00–4.07 Å vs. 8CVP; 38MJ prepared with iberdomide first, then reopened by VVD-105917 for 30 min) from CLOSED "
        "(hinge 86.31–92.54°, TBD RMSD 21.65–23.53 Å, Δd[LON–TBD] = −8.8 Å, 100% sensor loop)."
    ),
    "figures/Figure2_CRBN_Iberdomide_OpenVsClosed_and_Pipeline.png": (
        "Figure 2. 3D Structural Orthogonality of 23 Strictly Sourced CRBN Sites, Deduplicated Clinical Pipeline, and CRL4 Human Genetic LOF Constraint. "
        "(A) Minimum heavy-atom distance to orthosteric ligands (lenalidomide 9SFM / iberdomide 9V0C) versus Cys287 allosteric ligands "
        "(VVD-105917 38MG/38MJ / SB-405483 9SFM) separating verified patient-observed MM variants (PMC12824623 Suppl. Table 2, blue circles; "
        "allosteric-contact LON variants R283K and I314S, amber squares) from canonical structural/functional controls (gray triangles) and Cys287 (star). "
        "Per-residue nearest allosteric-ligand distances (Allo. Min) span 12.29–20.09 Å across the 5 orthosteric/sensor-loop patient MM sites "
        "(12.29–25.22 Å across all observed residue–ligand pairs; 12.29–29.10 Å nearest-ligand and 12.29–37.65 Å across all pairs for all 14 patient + structural sites including Phe150), "
        "whereas orthosteric-neutral patient variant R283K (2.71 Å to SB-405483 N27; 3.31–4.17 Å to VVD-105917) and I314S (3.85 Å to SB-405483) directly contact the allosteric pocket. "
        "Inset shows matched iberdomide (8W7) forensics: 38MJ (19/33 atoms, BSA 208.6 Å²) vs. 9V0C (matched 19-atom BSA 328.2 Å² [1.57×] CRBN/DDB1-only "
        "and 389.9 Å² [1.87×] with IKZF3; full 33-atom BSA 471.0 Å² [2.26×]; RMSD 2.17 Å). "
        "(B) Live ClinicalTrials.gov v2 audit deduplicated by NCTId across 9 CRBN degraders (167 unique NCTs from 173 raw matches, 100 active, "
        "55 recruiting, 18 Phase 3/4 [*NCT07965841 vepdegestrant Phase 4 rollover], 28,226 total unique enrollment; 7/9 agents in Phase 3–4). "
        "(C) Live Open Targets Platform v4 gnomAD constraint contrasting heterozygous-LOF-tolerant CRBN (LOEUF 1.072, pLI 6.77 × 10⁻¹⁶, misZ −1.6) "
        "against essential CRL4 core subunits CUL4A (0.255, pLI 1.00), DDB1 (0.201, pLI 1.00), and CUL4B (0.069, pLI 1.00)."
    ),
    "figures/Figure3_IMiD_MM_Stratified_FAERS_Forest_and_DDI.png": (
        "Figure 3. Real-World OpenFDA FAERS Pharmacovigilance of CRBN IMiDs vs. Active Multiple Myeloma Comparators (Strictly Venous-Specific VTE). "
        "(A) Strictly Multiple Myeloma (MM)-stratified (N = 523,901 of 21,054,159 global reports) MM-background-referenced forest plot (each drug compared against all other MM reports in the N = 523,901 stratum; ROR and 95% Wald CI, log scale) "
        "across six AE clusters using an exact 12-PT venous VTE definition (verified 0 hits on arterial 10241807 and unlisted 10037941), showing elevated venous VTE for "
        "thalidomide (ROR 2.49), carfilzomib (ROR 1.52), and lenalidomide (ROR 1.27), pomalidomide neutropenia (5.08%, ROR 1.60), and thalidomide/bortezomib neuropathy. "
        "(B) Disjoint MM cohort reporting odds ratios (95% Wald CI, log scale) quantifying dexamethasone co-reporting associations for venous VTE "
        "(Any IMiD OR 1.86, p = 1.57 × 10⁻¹⁶¹; Len 1.91; Pom 1.80) and severe infection/sepsis (Any IMiD OR 1.63, p < 10⁻³⁰⁰), disjoint class contrasts "
        "(Any IMiD vs. bortezomib: venous VTE OR 1.55, p = 2.22 × 10⁻¹⁶; neutropenia OR 0.78), and head-to-head IMiD divergence including pomalidomide vs. "
        "lenalidomide neutropenia (4.86% vs. 2.93%, OR 1.69, p = 8.90 × 10⁻¹⁶²; *listed in POMALYST §5.5 vs. REVLIMID Boxed Warning)."
    ),
    "figures/Figure4_CRBN_Cys287_Bidirectional_Analogs_2D_RDKit.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures and 3D-Overlay-Verified Physicochemical Space of Eight Bidirectional CRBN Cys287 Analogs (In Silico Hypotheses). "
        "Top row displays intact free-drug VVD-105917 (restored C01=C02 acrylamide, (3R,4S)-3-fluoropiperidine, MW 380.4, CNS MPO 4.62), non-covalent closure "
        "co-agonist SB-405483 (PDB A1CEG, MW 360.4, CNS MPO 3.21), orthosteric iberdomide (8W7), and the Crippen cLogP vs. TPSA physicochemical map across "
        "all 10 benchmarks and 8 analogs. Middle row (crimson): Series A open-trapping off-switch hypotheses CRBN-OFF-1 (reversible-covalent (E)-2-cyano-"
        "3-cyclopropylacrylamide, TPSA 86.4 Å²), CRBN-OFF-2 (α-fluoroacrylamide), CRBN-OFF-3 (but-2-ynamide, QED 0.747, MPO 4.69), and sterically isomorphic "
        "CRBN-OFF-4 (2-methoxypyridin-3-yl aza-isostere retaining parent acrylamide, cLogP 3.13, MPO 5.21). Bottom row (blue): Series B closure co-agonist "
        "hypotheses CRBN-ON-1 (4-F-benzyloxy aromatic CYP shield), exact 6-cyano regioisomer CRBN-ON-2 (1H-6-cyanoindazole-3-carboxamide, Brenk = 0, "
        "6-CN within 0.17 Å of A1CEG.N27), combined lead CRBN-ON-3 (4-F + 1H-6-CN-indazole, Brenk = 0, N27 offset 0.25 Å), and sterically isomorphic "
        "pyrazine-core CRBN-ON-4 (cLogP 3.19, Brenk = 0, N27 offset 0.24 Å). All 8 analogs pass canonical SMILES round-trip with BasN = 0, PAINS = 0, "
        "0 Lipinski violations, and 0 steric clashes < 2.5 Å on rigid 3D Kabsch crystal overlay onto 38MG or 9SFM."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    # Full printable width (7.50 in) with balanced heights and LaTeX-style top-of-page flow
    # First remove the 4 inline figure placeholder paragraphs, then place each figure cleanly
    # so zero 35-50% bottom whitespace voids occur before large 2-row figures.
    fig_specs = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_CRBN_Cys287_SignSwitch_Structural_Forensics\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_CRBN_Cys287_SignSwitch_Structural_Forensics.png", 5.45),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_CRBN_Iberdomide_OpenVsClosed_and_Pipeline\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_CRBN_Iberdomide_OpenVsClosed_and_Pipeline.png", 5.45),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_IMiD_MM_Stratified_FAERS_Forest_and_DDI\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_IMiD_MM_Stratified_FAERS_Forest_and_DDI.png", 6.05),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>Figure4_CRBN_Cys287_Bidirectional_Analogs_2D_RDKit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure4_CRBN_Cys287_Bidirectional_Analogs_2D_RDKit.png", 5.75),
        ),
    ]
    figs: list[str] = []
    for pat, fig_html in fig_specs:
        html, n = re.subn(pat, "", html)
        if n != 1:
            raise RuntimeError(f"Expected 1 match for figure placeholder {pat}, got {n}")
        figs.append(fig_html)

    # Remove <hr /> immediately adjacent to removed placeholders to keep clean vertical flow
    # Place Figure 1 right after Section 2.2 opening bullet list (fills Page 4 cleanly, Fig 1 sits top of Page 5)
    m1 = re.search(r"IKZF3 recruitment\.?</strong>\.?</li>\s*</ul>", html)
    assert m1, "Anchor for Figure 1 not found"
    html = html[:m1.end()] + "\n" + figs[0] + "\n" + html[m1.end():]

    # Place Figure 2 right after Table 3 footnote (keeps ALL of Table 3 intact on Page 7 with ZERO void!)
    m2 = re.search(r"intrinsic SALL4 teratogenic potency\.</em></p>", html)
    assert m2, "Anchor for Figure 2 not found"
    html = html[:m2.end()] + "\n" + figs[1] + "\n" + html[m2.end():]

    # Place Figure 3 right after Section 2.4 Para 1 (Page 10 ends ~93% full after Table 4 + Para 1;
    # Figure 3 opens Page 11 cleanly above Para 2, keeping ALL of Table 5 intact on Page 12!)
    m3 = re.search(r"ortho-aminophenol ring\.</p>", html)
    assert m3, "Anchor for Figure 3 not found"
    html = html[:m3.end()] + "\n" + figs[2] + "\n" + html[m3.end():]

    # Place Figure 4 at the end of Section 2.4 (right before Section 3 Discussion)
    m4 = re.search(r"(<hr\s*/?>\s*<h2>3\. Discussion</h2>)", html)
    assert m4, "Anchor for Figure 4 not found"
    html = html[:m4.start()] + "\n" + figs[3] + "\n" + html[m4.start():]

    positions = [html.find(f"<figcaption>Figure {i}.") for i in (1, 2, 3, 4)]
    assert all(p > 0 for p in positions) and positions == sorted(positions), f"Figure order error: {positions}"
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    # Keep natural page flow (no artificial page-breaks before Table 2 or Table 5 causing bottom whitespace voids!)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*(?:Note|Methodological)|NR =)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability[^<]*</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Typographic non-breaking protection: zero orphan Å), zero breaks after n =, zero mid-CI or mid-sci-notation breaks
    html = re.sub(r"\((\d+\.\d+–\d+\.\d+)\)", r'<span class="ci-nowrap">(\1)</span>', html)
    html = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM)", r"\1&nbsp;\2", html)
    html = re.sub(r"\bn\s*=\s*(\d)", r"n&nbsp;=&nbsp;\1", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = html.replace("BasN = 0", "BasN&nbsp;=&nbsp;0")
    html = html.replace("(9SFM, Å)", '<span class="ci-nowrap">(9SFM,&nbsp;Å)</span>')
    html = html.replace("(38MJ / 9SFM, Å)", '<span class="ci-nowrap">(38MJ/9SFM,&nbsp;Å)</span>')
    html = html.replace("(38MG / 38MJ, Å)", '<span class="ci-nowrap">(38MG/38MJ,&nbsp;Å)</span>')
    html = html.replace("(Len 9SFM / Iber 9V0C, Å)", '<span class="ci-nowrap">(Len/Iber,&nbsp;Å)</span>')
    html = html.replace("<em>(Ser. ", "<em>(Ser.&nbsp;")
    html = re.sub(r"(<th[^>]*>)HBD/HBA(</th>)", r"\1HBD/<br>HBA\2", html)
    html = html.replace("(&lt; ", "(&lt;&nbsp;")
    html = html.replace("<code>&lt; 10⁻³⁰⁰</code> (<code>&lt; 10⁻³⁰⁰</code>)",
                        '<span class="ci-nowrap"><code>&lt;&nbsp;10⁻³⁰⁰</code></span><br><span class="ci-nowrap">(<code>&lt;&nbsp;10⁻³⁰⁰</code>)</span>')
    html = re.sub(r"\(<code>([^<]+)</code>\)", r'<span class="ci-nowrap">(<code>\1</code>)</span>', html)
    html = re.sub(r"\(<code>([^<]+)</code>,\s*NS\)", r'<span class="ci-nowrap">(<code>\1</code>, NS)</span>', html)

    def wrap_short_code(m):
        inner = m.group(1)
        if len(inner) <= 24 and " " not in inner.replace("\u00a0", "").replace("&nbsp;", ""):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.48in 0.50in 0.54in 0.50in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.35pt;
  line-height: 1.34;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.4pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6.5pt 0;
  padding-bottom: 4.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.4pt;
  color: #0f172a;
  margin: 9.0pt 0 3.8pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.15pt;
  color: #1e3a8a;
  margin: 7.5pt 0 3.0pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.8pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.40; font-size: 8.2pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 6.5pt 0 2.5pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 8.15pt; }
p.table-footnote { font-size: 6.95pt; line-height: 1.26; color: #334155; text-align: left; hyphens: none; margin: -3.5pt 0 6.0pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 6.0pt 0; }
ul, ol { margin: 2.2pt 0 4.8pt 0; padding-left: 14.5pt; }
li { margin-bottom: 2.1pt; text-align: left; }
ol.refs-list { font-size: 6.7pt; line-height: 1.21; margin-top: 1.5pt; }
ol.refs-list li { margin-bottom: 0.85pt; }
ol.refs-list code { font-size: 6.1pt; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.0pt;
  background: #f1f5f9;
  padding: 0.3pt 0.5pt;
  border-radius: 1.5pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap { white-space: nowrap; overflow-wrap: normal; hyphens: none; }
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }

table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.0pt 0 6.5pt 0;
  font-size: 6.3pt;
  line-height: 1.22;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.5pt 2.6pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.85pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl td {
  padding: 2.2pt 2.6pt;
  border-bottom: 0.45pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }

/* Table 1: 11 columns (PDB Structural Forensics) */
table.tbl-1 { font-size: 5.9pt; }
table.tbl-1 th, table.tbl-1 td { padding: 2.0pt 2.1pt; }
table.tbl-1 th:nth-child(1) { width: 5.2%; }
table.tbl-1 th:nth-child(2) { width: 8.2%; }
table.tbl-1 th:nth-child(3) { width: 6.0%; }
table.tbl-1 th:nth-child(4) { width: 15.0%; }
table.tbl-1 th:nth-child(5) { width: 9.0%; text-align: right; }
table.tbl-1 th:nth-child(6) { width: 8.6%; text-align: right; }
table.tbl-1 th:nth-child(7) { width: 9.8%; text-align: right; }
table.tbl-1 th:nth-child(8) { width: 10.6%; text-align: right; }
table.tbl-1 th:nth-child(9) { width: 9.2%; text-align: right; }
table.tbl-1 th:nth-child(10) { width: 9.1%; text-align: right; }
table.tbl-1 th:nth-child(11) { width: 9.3%; text-align: right; }
table.tbl-1 td:nth-child(n+5) { text-align: right; }

/* Table 2: 8 columns (23 Strictly Sourced CRBN Sites) */
table.tbl-2 { font-size: 5.85pt; line-height: 1.15; }
table.tbl-2 th, table.tbl-2 td { padding: 1.7pt 2.2pt; }
table.tbl-2 th:nth-child(1) { width: 11.2%; }
table.tbl-2 th:nth-child(2) { width: 27.6%; }
table.tbl-2 th:nth-child(3) { width: 10.6%; text-align: right; }
table.tbl-2 th:nth-child(4) { width: 11.0%; text-align: right; }
table.tbl-2 th:nth-child(5) { width: 8.2%; text-align: right; }
table.tbl-2 th:nth-child(6) { width: 7.4%; text-align: right; }
table.tbl-2 th:nth-child(7) { width: 13.0%; text-align: right; }
table.tbl-2 th:nth-child(8) { width: 11.0%; text-align: center; }
table.tbl-2 td:nth-child(n+3):nth-child(-n+7) { text-align: right; white-space: nowrap; }
table.tbl-2 td:nth-child(8) { text-align: center; white-space: nowrap; }

/* Table 3: 7 columns (MM-Stratified FAERS) */
table.tbl-3 { font-size: 6.0pt; }
table.tbl-3 th:nth-child(1) { width: 16.0%; }
table.tbl-3 th:nth-child(n+2) { width: 14.0%; }

/* Table 4: 6 columns (Disjoint Co-Reporting & H2H IMiDs) */
table.tbl-4 { font-size: 5.8pt; line-height: 1.15; }
table.tbl-4 th, table.tbl-4 td { padding: 1.6pt 2.2pt; }
table.tbl-4 th:nth-child(1) { width: 24.5%; }
table.tbl-4 th:nth-child(2) { width: 14.5%; }
table.tbl-4 th:nth-child(3) { width: 16.2%; text-align: right; }
table.tbl-4 th:nth-child(4) { width: 16.2%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 12.1%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 16.5%; text-align: right; }
table.tbl-4 td:nth-child(n+3) { text-align: right; }

/* Table 5: 11 columns (RDKit Analogs + SMILES + 3D Overlay; >=6.0 pt print legibility) */
table.tbl-5 { font-size: 6.35pt; line-height: 1.18; }
table.tbl-5 th, table.tbl-5 td { padding: 1.8pt 1.6pt; }
table.tbl-5 code { font-size: 6.0pt; padding: 0.1pt 0.35pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-5 td:nth-child(3) code { word-break: break-all; }
table.tbl-5 th:nth-child(1) { width: 9.8%; }
table.tbl-5 th:nth-child(2) { width: 12.2%; }
table.tbl-5 th:nth-child(3) { width: 24.4%; }
table.tbl-5 th:nth-child(4) { width: 5.5%; text-align: right; }
table.tbl-5 th:nth-child(5) { width: 4.8%; text-align: right; }
table.tbl-5 th:nth-child(6) { width: 5.5%; text-align: right; }
table.tbl-5 th:nth-child(7) { width: 5.6%; text-align: center; }
table.tbl-5 th:nth-child(8) { width: 4.8%; text-align: right; }
table.tbl-5 th:nth-child(9) { width: 4.8%; text-align: right; }
table.tbl-5 th:nth-child(10) { width: 4.6%; text-align: right; }
table.tbl-5 th:nth-child(11) { width: 18.0%; }
table.tbl-5 td:nth-child(n+4):nth-child(-n+10) { white-space: nowrap; text-align: right; }
table.tbl-5 td:nth-child(7) { text-align: center; }

figure.pub-fig {
  margin: 5.5pt 0 7.0pt 0;
  padding: 4.0pt 5.0pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 100%; max-width: 100%; height: auto; object-fit: contain; display: block; margin: 0 auto 3.2pt auto; }
figure.pub-fig figcaption { font-size: 6.95pt; line-height: 1.29; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>Bidirectional Allosteric Control of CRBN via the Cryptic Cys287 Switch</title>"
        f"<style>{CSS}</style></head><body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    import pymupdf
    doc = pymupdf.open(PDF_PATH)
    page_count = len(doc)
    doc.set_metadata({
        "title": "Bidirectional Allosteric Control of the CRL4-CRBN E3 Ubiquitin Ligase via the Cryptic Cys287 Switch",
        "author": "Jacob M. Bailey",
        "subject": "CRBN Cys287 Allosteric Switch: 3D PDB Shrake-Rupley SASA Forensics, OpenFDA FAERS (Venous VTE), Deduplicated Clinical Pipeline, Human Genetics & 3D-Overlay-Verified RDKit Analog Design",
        "keywords": "CRBN, cereblon, Cys287, VVD-105917, SB-405483, iberdomide, IMiD, CELMoD, PROTAC, Shrake-Rupley SASA, OpenFDA FAERS, RDKit",
    })
    tmp_pdf = PDF_PATH.with_suffix(".meta.pdf")
    doc.save(tmp_pdf, deflate=True)
    doc.close()
    tmp_pdf.replace(PDF_PATH)
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB, {page_count} pages)")


if __name__ == "__main__":
    main()
