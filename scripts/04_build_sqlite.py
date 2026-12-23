#!/usr/bin/env python3
"""
Step 5.1: Load QC, VEP/ClinVar, 3D structural context, and PubMed evidence
into a normalized 4-table SQLite database (results/variant_intel.db).
"""

import argparse
import csv
import json
import os
import sqlite3


SCHEMA_SQL = """
PRAGMA foreign_keys = ON;

DROP TABLE IF EXISTS literature_evidence;
DROP TABLE IF EXISTS structural_context;
DROP TABLE IF EXISTS annotations;
DROP TABLE IF EXISTS variants;

CREATE TABLE variants (
    variant_key TEXT PRIMARY KEY,
    chrom TEXT NOT NULL,
    pos INTEGER NOT NULL,
    ref TEXT NOT NULL,
    alt TEXT NOT NULL,
    qual REAL,
    dp INTEGER,
    filter_status TEXT
);

CREATE TABLE annotations (
    variant_key TEXT PRIMARY KEY,
    gene TEXT,
    hgvsp TEXT,
    uniprot_id TEXT,
    protein_pos INTEGER,
    consequence TEXT,
    gnomad_sas_af REAL,
    sift_prediction TEXT,
    polyphen_prediction TEXT,
    clinvar_significance TEXT,
    shortlisted_for_3d INTEGER NOT NULL,
    review_status TEXT NOT NULL,
    FOREIGN KEY (variant_key) REFERENCES variants(variant_key)
);

CREATE TABLE structural_context (
    variant_key TEXT PRIMARY KEY,
    aa_property_shift TEXT,
    structure_source TEXT NOT NULL,
    structure_id TEXT,
    chain_id TEXT,
    mapped_resnum INTEGER,
    resolution_A REAL,
    bfactor_or_qmean REAL,
    rsa REAL,
    burial_state TEXT,
    nearest_ligand TEXT,
    nearest_ligand_dist_A REAL,
    structural_flag TEXT NOT NULL,
    render_png TEXT,
    FOREIGN KEY (variant_key) REFERENCES variants(variant_key)
);

CREATE TABLE literature_evidence (
    variant_key TEXT PRIMARY KEY,
    pubmed_count INTEGER NOT NULL DEFAULT 0,
    pubmed_pmids TEXT,
    FOREIGN KEY (variant_key) REFERENCES variants(variant_key)
);
"""


def assign_review_status(clinvar_sig: str, shortlisted: bool) -> str:
    sig = (clinvar_sig or "").lower()
    if not shortlisted or "skipped" in sig:
        return "AUTO_BENIGN_COMMON"
    if "uncertain" in sig or "conflicting" in sig or not sig or "not found" in sig:
        return "NEEDS_CURATOR_REVIEW"
    if "pathogenic" in sig or "drug response" in sig:
        return "HIGH_PRIORITY_CLINICAL"
    if "benign" in sig:
        return "LOW_PRIORITY_BENIGN"
    return "NEEDS_CURATOR_REVIEW"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--filtered-tsv", required=True)
    parser.add_argument("--annotated-json", required=True)
    parser.add_argument("--structural-json", required=True)
    parser.add_argument("--out-db", required=True)
    args = parser.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.out_db)), exist_ok=True)
    conn = sqlite3.connect(args.out_db)
    conn.executescript(SCHEMA_SQL)
    cur = conn.cursor()

    # 1) Load variants table
    with open(args.filtered_tsv, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            vkey = row.get("variant_key") or f"{row['chrom']}:{row['pos']}:{row['ref']}:{row['alt']}"
            cur.execute(
                """
                INSERT INTO variants (variant_key, chrom, pos, ref, alt, qual, dp, filter_status)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    vkey,
                    row["chrom"],
                    int(row["pos"]),
                    row["ref"],
                    row["alt"],
                    float(row["qual"]) if row.get("qual") not in (None, "", ".") else None,
                    int(row["dp"]) if row.get("dp") not in (None, "", ".") else None,
                    row.get("filter_status") or row.get("original_filter") or "PASS",
                ),
            )

    # 2) Load annotations + literature_evidence tables
    with open(args.annotated_json) as f:
        annotated = json.load(f)

    for a in annotated:
        shortlisted = bool(a.get("shortlisted_for_3d"))
        review_status = assign_review_status(a.get("clinvar_significance", ""), shortlisted)
        cur.execute(
            """
            INSERT INTO annotations (
                variant_key, gene, hgvsp, uniprot_id, protein_pos, consequence,
                gnomad_sas_af, sift_prediction, polyphen_prediction,
                clinvar_significance, shortlisted_for_3d, review_status
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                a["variant_key"],
                a.get("gene"),
                a.get("hgvsp"),
                a.get("uniprot_id"),
                int(a["protein_pos"]) if a.get("protein_pos") not in (None, "") else None,
                a.get("consequence"),
                float(a["gnomad_sas_af"]) if a.get("gnomad_sas_af") not in (None, "") else 0.0,
                a.get("sift_prediction"),
                a.get("polyphen_prediction"),
                a.get("clinvar_significance"),
                1 if shortlisted else 0,
                review_status,
            ),
        )

        pmids = a.get("pubmed_pmids") or a.get("pmids") or []
        pmid_str = ",".join(str(p) for p in pmids) if isinstance(pmids, list) else str(pmids)
        cur.execute(
            """
            INSERT INTO literature_evidence (variant_key, pubmed_count, pubmed_pmids)
            VALUES (?, ?, ?)
            """,
            (a["variant_key"], int(a.get("pubmed_count") or 0), pmid_str),
        )

    # 3) Load structural_context table
    with open(args.structural_json) as f:
        structural = json.load(f)

    for s in structural:
        cur.execute(
            """
            INSERT INTO structural_context (
                variant_key, aa_property_shift, structure_source, structure_id,
                chain_id, mapped_resnum, resolution_A, bfactor_or_qmean, rsa,
                burial_state, nearest_ligand, nearest_ligand_dist_A,
                structural_flag, render_png
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                s["variant_key"],
                s.get("aa_property_shift"),
                s["structure_source"],
                s.get("structure_id"),
                s.get("chain_id"),
                s.get("mapped_resnum"),
                s.get("resolution_A"),
                s.get("bfactor_or_qmean"),
                s.get("rsa"),
                s.get("burial_state"),
                s.get("nearest_ligand"),
                s.get("nearest_ligand_dist_A"),
                s["structural_flag"],
                s.get("render_png"),
            ),
        )

    conn.commit()

    print(f"SQLite database built: {args.out_db}")
    for tbl in ["variants", "annotations", "structural_context", "literature_evidence"]:
        cnt = cur.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        print(f"  Table {tbl:20s}: {cnt} rows")

    print("\nReview status breakdown:")
    for status, cnt in cur.execute(
        "SELECT review_status, COUNT(*) FROM annotations GROUP BY review_status ORDER BY COUNT(*) DESC"
    ):
        print(f"  {status:25s}: {cnt}")

    conn.close()


if __name__ == "__main__":
    main()
