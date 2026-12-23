#!/usr/bin/env python3
"""
Step 5.2: Automated QA & Benchmark Validation against data/expected_truth.json.
Exits 0 on full PASS, 1 on any assertion failure (CI/CD & Nextflow QA gate).
"""

import argparse
import json
import os
import sqlite3
import sys


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", required=True)
    parser.add_argument("--qc-metrics", required=True)
    parser.add_argument("--truth-json", required=True)
    parser.add_argument("--out-json", required=True)
    args = parser.parse_args()

    with open(args.truth_json) as f:
        truth = json.load(f)
    with open(args.qc_metrics) as f:
        qc = json.load(f)

    conn = sqlite3.connect(args.db)
    conn.row_factory = sqlite3.Row
    cur = conn.cursor()

    checks = []

    def record(name: str, passed: bool, detail: str):
        checks.append({"check": name, "status": "PASS" if passed else "FAIL", "detail": detail})
        icon = "PASS" if passed else "FAIL"
        print(f"  [{icon}] {name}: {detail}")

    print("Running VarStruct-Pipe QA Validation Suite...")

    # 1. Schema & foreign key integrity
    expected_tables = {"variants", "annotations", "structural_context", "literature_evidence"}
    actual_tables = {
        r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
    }
    fk_errors = cur.execute("PRAGMA foreign_key_check").fetchall()
    record(
        "schema_and_foreign_keys",
        expected_tables.issubset(actual_tables) and len(fk_errors) == 0,
        f"tables={len(expected_tables & actual_tables)}/4, fk_violations={len(fk_errors)}",
    )

    # Fetch DB maps
    db_variants = {r["variant_key"]: dict(r) for r in cur.execute("SELECT * FROM variants")}
    db_ann = {r["variant_key"]: dict(r) for r in cur.execute("SELECT * FROM annotations")}
    db_struct = {r["variant_key"]: dict(r) for r in cur.execute("SELECT * FROM structural_context")}

    truth_vars = truth["variants"]

    # 2. QC counts & 100% artifact rejection
    artifacts = [v["variant_key"] for v in truth_vars if v["truth_category"] == "ARTIFACT"]
    leaked_artifacts = [k for k in artifacts if k in db_variants]
    exp_counts = truth["expected_counts"]
    counts_ok = (
        qc["counts"]["raw_vcf_records"] == exp_counts["raw_vcf_records"]
        and qc["counts"]["qc_passed_alleles"] == exp_counts["qc_passed_alleles"]
        and qc["counts"]["qc_failed_records"] == exp_counts["qc_failed_records"]
    )
    record(
        "artifact_rejection_and_qc_counts",
        len(leaked_artifacts) == 0 and counts_ok,
        f"rejected={len(artifacts) - len(leaked_artifacts)}/{len(artifacts)} artifacts, "
        f"passed_alleles={len(db_variants)}/{exp_counts['qc_passed_alleles']}",
    )

    # 3. Multi-allelic normalization
    multi_keys = [v["variant_key"] for v in truth_vars if v.get("from_multiallelic")]
    multi_found = [k for k in multi_keys if k in db_variants and k in db_ann]
    record(
        "multiallelic_splitting",
        len(multi_found) == len(multi_keys) and len(multi_keys) > 0,
        f"captured={len(multi_found)}/{len(multi_keys)} split alleles ({', '.join(multi_found)})",
    )

    # 4. 100% Pathogenic control capture & 3D mapping
    path_keys = [v["variant_key"] for v in truth_vars if v["truth_category"] == "PATHOGENIC"]
    path_shortlisted = [k for k in path_keys if k in db_ann and db_ann[k]["shortlisted_for_3d"] == 1]
    path_mapped = [
        k for k in path_keys
        if k in db_struct and db_struct[k]["structure_source"] in ("RCSB_PDB", "SWISS_MODEL")
    ]
    record(
        "pathogenic_control_capture",
        len(path_shortlisted) == len(path_keys) and len(path_mapped) == len(path_keys),
        f"shortlisted={len(path_shortlisted)}/{len(path_keys)}, 3d_mapped={len(path_mapped)}/{len(path_keys)}",
    )

    # 5. Common South Asian (gnomAD SAS) benign filtering
    common_keys = [
        v["variant_key"] for v in truth_vars
        if v.get("expected_qc_pass") and v.get("expected_rare_sas") is False
    ]
    common_filtered = [
        k for k in common_keys
        if k in db_ann and db_ann[k]["shortlisted_for_3d"] == 0 and db_ann[k]["review_status"] == "AUTO_BENIGN_COMMON"
    ]
    record(
        "gnomad_sas_common_benign_filter",
        len(common_filtered) == len(common_keys),
        f"excluded_from_3d={len(common_filtered)}/{len(common_keys)} common polymorphisms",
    )

    # 6. Human-in-the-loop VUS curation guardrail
    vus_keys = [v["variant_key"] for v in truth_vars if v["truth_category"] == "VUS"]
    vus_flagged = [
        k for k in vus_keys
        if k in db_ann and db_ann[k]["review_status"] == "NEEDS_CURATOR_REVIEW"
    ]
    record(
        "vus_human_in_the_loop_guardrail",
        len(vus_flagged) == len(vus_keys),
        f"flagged_needs_review={len(vus_flagged)}/{len(vus_keys)} VUS",
    )

    # 7. Disordered loop flag, RSA bounds, and PyMOL render file existence
    brca1_loop = db_struct.get("chr17:43099787:A:G", {})
    loop_ok = brca1_loop.get("structure_source") == "UNRESOLVED" or (
        brca1_loop.get("structural_flag") == "LOW_CONFIDENCE_SWISSMODEL_LOOP"
    )
    bad_rsa = [
        k for k, s in db_struct.items()
        if s["rsa"] is not None and not (0.0 <= float(s["rsa"]) <= 1.0)
    ]
    render_paths = [s["render_png"] for s in db_struct.values() if s.get("render_png")]
    missing_pngs = [p for p in render_paths if not os.path.exists(p)]
    record(
        "structural_integrity_and_renders",
        loop_ok and len(bad_rsa) == 0 and len(render_paths) > 0 and len(missing_pngs) == 0,
        f"disordered_control_flagged={loop_ok}, rsa_errors={len(bad_rsa)}, "
        f"verified_pngs={len(render_paths) - len(missing_pngs)}/{len(render_paths)}",
    )

    conn.close()

    overall_pass = all(c["status"] == "PASS" for c in checks)
    report = {
        "overall_status": "PASS" if overall_pass else "FAIL",
        "passed_checks": sum(1 for c in checks if c["status"] == "PASS"),
        "total_checks": len(checks),
        "checks": checks,
    }

    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(report, f, indent=2)

    print(f"\nQA Result: {report['overall_status']} ({report['passed_checks']}/{report['total_checks']} checks passed)")
    print(f"Report written to: {args.out_json}")
    sys.exit(0 if overall_pass else 1)


if __name__ == "__main__":
    main()
