#!/usr/bin/env python3
"""
Step 6.1: Generate a self-contained clinical HTML report (results/clinical_variant_report.html)
from SQLite DB, QC metrics, QA validation report, and headless PyMOL 3D renders.
"""

import argparse
import base64
import html
import json
import os
import sqlite3
from datetime import datetime


def img_to_base64(path: str) -> str:
    if not path or not os.path.exists(path):
        return ""
    with open(path, "rb") as f:
        return base64.b64encode(f.read()).decode("ascii")


def status_badge(status: str) -> str:
    colors = {
        "HIGH_PRIORITY_CLINICAL": ("#b91c1c", "#fee2e2"),
        "NEEDS_CURATOR_REVIEW": ("#b45309", "#fef3c7"),
        "AUTO_BENIGN_COMMON": ("#047857", "#d1fae5"),
        "LOW_PRIORITY_BENIGN": ("#1d4ed8", "#dbeafe"),
    }
    fg, bg = colors.get(status, ("#374151", "#f3f4f6"))
    return (
        f'<span style="background:{bg};color:{fg};padding:3px 8px;border-radius:12px;'
        f'font-size:11px;font-weight:600;white-space:nowrap;">{html.escape(status)}</span>'
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", required=True)
    parser.add_argument("--qc-metrics", required=True)
    parser.add_argument("--qa-report", required=True)
    parser.add_argument("--out-html", required=True)
    args = parser.parse_args()

    with open(args.qc_metrics) as f:
        qc = json.load(f)
    with open(args.qa_report) as f:
        qa = json.load(f)

    conn = sqlite3.connect(args.db)
    conn.row_factory = sqlite3.Row
    cur = conn.cursor()

    rows = cur.execute(
        """
        SELECT
            v.variant_key, v.qual, v.dp,
            a.gene, a.hgvsp, a.uniprot_id, a.gnomad_sas_af,
            a.clinvar_significance, a.shortlisted_for_3d, a.review_status,
            s.structure_source, s.structure_id, s.resolution_A, s.rsa,
            s.burial_state, s.nearest_ligand, s.nearest_ligand_dist_A,
            s.structural_flag, s.render_png,
            l.pubmed_count
        FROM variants v
        JOIN annotations a ON v.variant_key = a.variant_key
        LEFT JOIN structural_context s ON v.variant_key = s.variant_key
        LEFT JOIN literature_evidence l ON v.variant_key = l.variant_key
        ORDER BY
            CASE a.review_status
                WHEN 'HIGH_PRIORITY_CLINICAL' THEN 1
                WHEN 'NEEDS_CURATOR_REVIEW' THEN 2
                WHEN 'LOW_PRIORITY_BENIGN' THEN 3
                ELSE 4
            END,
            a.gene, a.protein_pos
        """
    ).fetchall()

    gene_counts = cur.execute(
        """
        SELECT a.gene,
               COUNT(*) AS total,
               SUM(CASE WHEN s.structure_source IN ('RCSB_PDB','SWISS_MODEL') THEN 1 ELSE 0 END) AS mapped_3d
        FROM annotations a
        LEFT JOIN structural_context s ON a.variant_key = s.variant_key
        GROUP BY a.gene ORDER BY a.gene
        """
    ).fetchall()
    conn.close()

    total_passed = len(rows)
    high_pri = sum(1 for r in rows if r["review_status"] == "HIGH_PRIORITY_CLINICAL")
    needs_rev = sum(1 for r in rows if r["review_status"] == "NEEDS_CURATOR_REVIEW")
    mapped_3d = sum(1 for r in rows if r["structure_source"] in ("RCSB_PDB", "SWISS_MODEL"))

    # Build gene bars
    gene_bars_html = ""
    for g in gene_counts:
        pct = int((g["mapped_3d"] / max(g["total"], 1)) * 100)
        gene_bars_html += f"""
        <div style="margin-bottom:10px;">
          <div style="display:flex;justify-content:space-between;font-size:13px;margin-bottom:4px;">
            <strong>{html.escape(g['gene'])}</strong>
            <span>{g['mapped_3d']}/{g['total']} QC-passed alleles 3D-mapped ({pct}%)</span>
          </div>
          <div style="background:#e5e7eb;border-radius:6px;height:10px;overflow:hidden;">
            <div style="background:#2563eb;width:{pct}%;height:100%;"></div>
          </div>
        </div>
        """

    # Build variant table rows
    table_rows_html = ""
    for r in rows:
        struct_cell = (
            f"{r['structure_id']} ({r['resolution_A']} Å)"
            if r["structure_source"] == "RCSB_PDB"
            else (r["structure_source"] or "Skipped (Common)")
        )
        burial_cell = f"{r['burial_state']} ({r['rsa']})" if r["rsa"] is not None else "—"
        lig_cell = (
            f"{r['nearest_ligand']} ({r['nearest_ligand_dist_A']} Å)"
            if r["nearest_ligand"]
            else "—"
        )
        table_rows_html += f"""
        <tr>
          <td><strong>{html.escape(r['gene'] or '')}</strong><br><span class="muted">{html.escape(r['hgvsp'] or '')}</span></td>
          <td class="mono">{html.escape(r['variant_key'])}</td>
          <td>{r['gnomad_sas_af']:.4f}</td>
          <td>{html.escape(r['clinvar_significance'] or '—')}</td>
          <td>{status_badge(r['review_status'])}</td>
          <td>{html.escape(struct_cell)}</td>
          <td>{html.escape(burial_cell)}</td>
          <td>{html.escape(lig_cell)}</td>
          <td style="text-align:center;">{r['pubmed_count']}</td>
        </tr>
        """

    # Build 3D gallery cards
    gallery_html = ""
    for r in rows:
        if r["render_png"] and os.path.exists(r["render_png"]):
            b64 = img_to_base64(r["render_png"])
            lig_txt = f" | Nearest ligand: {r['nearest_ligand']} ({r['nearest_ligand_dist_A']} Å)" if r["nearest_ligand"] else ""
            gallery_html += f"""
            <div class="card">
              <img src="data:image/png;base64,{b64}" alt="{html.escape(r['gene'])} {html.escape(r['hgvsp'])}">
              <div class="card-body">
                <div class="card-title">{html.escape(r['gene'])} {html.escape(r['hgvsp'])}</div>
                <div class="muted">PDB {html.escape(r['structure_id'])} ({r['resolution_A']} Å) · {html.escape(r['burial_state'])} (RSA {r['rsa']}){html.escape(lig_txt)}</div>
              </div>
            </div>
            """

    # Build QA checklist
    qa_rows_html = ""
    for c in qa["checks"]:
        badge_bg = "#d1fae5" if c["status"] == "PASS" else "#fee2e2"
        badge_fg = "#047857" if c["status"] == "PASS" else "#b91c1c"
        qa_rows_html += f"""
        <tr>
          <td><span style="background:{badge_bg};color:{badge_fg};padding:2px 8px;border-radius:10px;font-weight:700;font-size:11px;">{c['status']}</span></td>
          <td class="mono">{html.escape(c['check'])}</td>
          <td>{html.escape(c['detail'])}</td>
        </tr>
        """

    now_str = datetime.now().strftime("%Y-%m-%d %H:%M")
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>VarStruct-Pipe Clinical Variant Report</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: #f8fafc; color: #0f172a; line-height: 1.5; }}
  .container {{ max-width: 1180px; margin: 0 auto; padding: 32px 24px 60px; }}
  .header {{ background: linear-gradient(135deg, #0f172a, #1e3a8a); color: #fff; padding: 28px 32px; border-radius: 14px; margin-bottom: 24px; }}
  .header h1 {{ margin: 0 0 6px; font-size: 26px; }}
  .header p {{ margin: 0; opacity: 0.88; font-size: 14px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 16px; margin-bottom: 24px; }}
  .kpi {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 12px; padding: 18px; }}
  .kpi-label {{ font-size: 12px; text-transform: uppercase; letter-spacing: 0.04em; color: #64748b; }}
  .kpi-val {{ font-size: 28px; font-weight: 700; margin-top: 6px; color: #0f172a; }}
  .kpi-sub {{ font-size: 12px; color: #475569; margin-top: 4px; }}
  .section {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 12px; padding: 22px 24px; margin-bottom: 24px; }}
  .section h2 {{ margin: 0 0 14px; font-size: 18px; color: #0f172a; border-bottom: 1px solid #f1f5f9; padding-bottom: 8px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
  th, td {{ text-align: left; padding: 10px 8px; border-bottom: 1px solid #f1f5f9; vertical-align: middle; }}
  th {{ background: #f8fafc; font-size: 11px; text-transform: uppercase; letter-spacing: 0.04em; color: #475569; }}
  .mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 12px; }}
  .muted {{ color: #64748b; font-size: 12px; }}
  .gallery {{ display: grid; grid-template-columns: repeat(3, 1fr); gap: 16px; }}
  .card {{ border: 1px solid #e2e8f0; border-radius: 10px; overflow: hidden; background: #fff; }}
  .card img {{ width: 100%; height: 210px; object-fit: cover; display: block; border-bottom: 1px solid #f1f5f9; }}
  .card-body {{ padding: 12px 14px; }}
  .card-title {{ font-weight: 700; font-size: 14px; margin-bottom: 4px; }}
  .footer-note {{ background: #eff6ff; border-left: 4px solid #2563eb; padding: 14px 18px; border-radius: 8px; font-size: 13px; color: #1e3a8a; }}
</style>
</head>
<body>
<div class="container">
  <div class="header">
    <h1>VarStruct-Pipe — Clinical Variant &amp; 3D Structural Interpretation Report</h1>
    <p>GRCh38 / hg38 · Hybrid RCSB PDB + SWISS-MODEL · Automated QA Gate · Generated {now_str}</p>
  </div>

  <div class="kpi-grid">
    <div class="kpi">
      <div class="kpi-label">QC Passed Alleles</div>
      <div class="kpi-val">{total_passed}</div>
      <div class="kpi-sub">{qc['counts']['raw_vcf_records']} raw records · {qc['counts']['qc_failed_records']} artifacts rejected</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">High-Priority Clinical</div>
      <div class="kpi-val" style="color:#b91c1c;">{high_pri}</div>
      <div class="kpi-sub">{needs_rev} flagged NEEDS_CURATOR_REVIEW</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">3D Experimental Coverage</div>
      <div class="kpi-val" style="color:#2563eb;">{mapped_3d}/20</div>
      <div class="kpi-sub">Rare missense mapped to RCSB PDB</div>
    </div>
    <div class="kpi">
      <div class="kpi-label">Automated QA Gate</div>
      <div class="kpi-val" style="color:#047857;">{qa['overall_status']}</div>
      <div class="kpi-sub">{qa['passed_checks']}/{qa['total_checks']} benchmark assertions passed</div>
    </div>
  </div>

  <div class="section">
    <h2>1. 3D Structural Coverage by Gene</h2>
    {gene_bars_html}
  </div>

  <div class="section">
    <h2>2. Prioritized 3D Structural Gallery (Headless Open-Source PyMOL)</h2>
    <p class="muted" style="margin-top:-6px;margin-bottom:14px;">Red sticks &amp; Cα sphere: target residue · Marine blue: 5 Å interaction neighborhood · Orange: organic ligand · Yellow: structural metal ion (e.g., Zn²⁺)</p>
    <div class="gallery">{gallery_html}</div>
  </div>

  <div class="section">
    <h2>3. Complete Annotated &amp; Prioritized Variant Table</h2>
    <table>
      <thead>
        <tr>
          <th>Gene / HGVSp</th>
          <th>GRCh38 Key</th>
          <th>gnomAD SAS</th>
          <th>ClinVar</th>
          <th>Curation Status</th>
          <th>3D Structure</th>
          <th>Burial (RSA)</th>
          <th>Nearest Ligand</th>
          <th>PubMed</th>
        </tr>
      </thead>
      <tbody>{table_rows_html}</tbody>
    </table>
  </div>

  <div class="section">
    <h2>4. Automated QA Benchmark Results</h2>
    <table>
      <thead><tr><th>Status</th><th>Check</th><th>Details</th></tr></thead>
      <tbody>{qa_rows_html}</tbody>
    </table>
  </div>

  <div class="footer-note">
    <strong>Clinical Governance &amp; Privacy Boundary:</strong> This portfolio demonstration uses synthetic GRCh38 benchmark VCF data with public Ensembl VEP / NCBI REST APIs. For real patient sequencing data (PHI), production deployment must run VEP offline against local Ensembl caches, local gnomAD/ClinVar mirrors, and air-gapped PDB archives. Variants flagged <code>NEEDS_CURATOR_REVIEW</code> require human molecular geneticist review under ACMG/AMP guidelines prior to clinical reporting.
  </div>
</div>
</body>
</html>
"""

    os.makedirs(os.path.dirname(os.path.abspath(args.out_html)), exist_ok=True)
    with open(args.out_html, "w") as f:
        f.write(html_doc)
    print(f"Clinical HTML report generated: {args.out_html}")


if __name__ == "__main__":
    main()
