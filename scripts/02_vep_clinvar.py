#!/usr/bin/env python3
"""
Step 3 (VarStruct-Pipe): Batch Ensembl VEP + gnomAD SAS + NCBI ClinVar & PubMed (Bio.Entrez) Annotator.
"""

import argparse
import csv
import json
import re
import time
from pathlib import Path

import requests
from Bio import Entrez

VEP_URL = "https://rest.ensembl.org/vep/homo_sapiens/region"
AA_3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}


def load_filtered_variants(tsv_path: Path) -> list[dict]:
    with open(tsv_path, "r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def query_vep_batch(variants: list[dict], cache_path: Path, use_cache: bool) -> list[dict]:
    if use_cache and cache_path.exists():
        print(f"Loading cached Ensembl VEP response from {cache_path}")
        return json.loads(cache_path.read_text(encoding="utf-8"))

    payload_variants = []
    for v in variants:
        chrom_no_chr = v["chrom"].replace("chr", "")
        payload_variants.append(f"{chrom_no_chr} {v['pos']} . {v['ref']} {v['alt']} . . .")

    params = {
        "canonical": 1,
        "uniprot": 1,
        "hgvs": 1,
        "af_gnomadg": 1,
        "af_gnomade": 1,
    }
    headers = {"Content-Type": "application/json", "Accept": "application/json"}

    print(f"Querying Ensembl VEP REST API for {len(payload_variants)} alleles...")
    resp = requests.post(VEP_URL, params=params, headers=headers, json={"variants": payload_variants}, timeout=90)
    resp.raise_for_status()
    vep_data = resp.json()
    cache_path.write_text(json.dumps(vep_data, indent=2), encoding="utf-8")
    return vep_data


def extract_gnomad_sas_af(vep_record: dict, alt_allele: str) -> tuple[float, str, list[str]]:
    """Return (sas_af, rsid_from_vep, clin_sig_from_vep)."""
    sas_af = None
    rsid_found = ""
    clin_sigs = []

    for col in vep_record.get("colocated_variants", []):
        cid = col.get("id", "")
        if cid.startswith("rs") and not rsid_found:
            rsid_found = cid
        if col.get("clin_sig"):
            clin_sigs.extend(col["clin_sig"])

        freqs = col.get("frequencies", {})
        allele_freqs = freqs.get(alt_allele, {})
        if "gnomadg_sas" in allele_freqs and allele_freqs["gnomadg_sas"] is not None:
            sas_af = float(allele_freqs["gnomadg_sas"])
        elif sas_af is None and "gnomade_sas" in allele_freqs and allele_freqs["gnomade_sas"] is not None:
            sas_af = float(allele_freqs["gnomade_sas"])

    return (0.0 if sas_af is None else sas_af), rsid_found, sorted(set(clin_sigs))


def pick_canonical_consequence(vep_record: dict) -> dict:
    """Pick the canonical protein-coding transcript consequence."""
    tcs = vep_record.get("transcript_consequences", [])
    canonical_coding = [t for t in tcs if t.get("canonical") == 1 and t.get("biotype") == "protein_coding"]
    if canonical_coding:
        return canonical_coding[0]
    canonical_any = [t for t in tcs if t.get("canonical") == 1]
    if canonical_any:
        return canonical_any[0]
    return tcs[0] if tcs else {}


def parse_hgvsp_short(hgvsp: str) -> tuple[str, str]:
    """Convert 'ENSP...:p.Arg175His' -> ('p.Arg175His', 'R175H')."""
    if not hgvsp or ":p." not in hgvsp:
        return "", ""
    p_three = "p." + hgvsp.split(":p.", 1)[1]
    m = re.match(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", p_three)
    if not m:
        return p_three, ""
    aa1 = AA_3_TO_1.get(m.group(1), "")
    aa2 = AA_3_TO_1.get(m.group(3), "")
    p_one = f"{aa1}{m.group(2)}{aa2}" if aa1 and aa2 else ""
    return p_three, p_one


def query_clinvar(gene: str, hgvsp_3: str, rsid: str) -> dict:
    """Query NCBI ClinVar via Bio.Entrez for clinical significance and condition."""
    queries = []
    if gene and hgvsp_3:
        queries.append(f'{gene}[gene] AND "{hgvsp_3}"')
    if rsid and rsid.startswith("rs"):
        queries.append(f"{rsid}[Variant Name] OR {rsid}")

    for q in queries:
        try:
            time.sleep(0.35)
            h = Entrez.esearch(db="clinvar", term=q, retmax=3)
            rec = Entrez.read(h, validate=False)
            h.close()
            ids = rec.get("IdList", [])
            if not ids:
                continue

            time.sleep(0.35)
            sh = Entrez.esummary(db="clinvar", id=ids[0])
            srec = Entrez.read(sh, validate=False)
            sh.close()

            doc = srec["DocumentSummarySet"]["DocumentSummary"][0]
            germline = doc.get("germline_classification", {})
            clin_sig = germline.get("description") or doc.get("clinical_significance", {}).get("description", "")
            review_status = germline.get("review_status") or doc.get("clinical_significance", {}).get("review_status", "")
            traits = [t.get("trait_name", "") for t in germline.get("trait_set", []) if t.get("trait_name")]
            return {
                "clinvar_id": str(ids[0]),
                "clinvar_significance": clin_sig or "Not reported",
                "clinvar_review_status": review_status or "",
                "clinvar_conditions": "; ".join(traits[:3]),
            }
        except Exception as exc:
            return {
                "clinvar_id": "",
                "clinvar_significance": f"QueryError: {exc}",
                "clinvar_review_status": "",
                "clinvar_conditions": "",
            }

    return {
        "clinvar_id": "",
        "clinvar_significance": "Not found in ClinVar",
        "clinvar_review_status": "",
        "clinvar_conditions": "",
    }


def query_pubmed(gene: str, hgvsp_3: str, hgvsp_1: str, max_pmids: int = 5) -> list[dict]:
    """Query NCBI PubMed via Bio.Entrez for linked PMIDs and article titles."""
    if not gene or not (hgvsp_3 or hgvsp_1):
        return []

    terms = []
    if hgvsp_1:
        terms.append(f'"{hgvsp_1}"[Title/Abstract]')
    if hgvsp_3:
        terms.append(f'"{hgvsp_3}"[Title/Abstract]')
    query = f"{gene}[Title/Abstract] AND ({' OR '.join(terms)})"

    try:
        time.sleep(0.35)
        h = Entrez.esearch(db="pubmed", term=query, retmax=max_pmids, sort="relevance")
        rec = Entrez.read(h, validate=False)
        h.close()
        pmids = rec.get("IdList", [])
        if not pmids:
            return []

        time.sleep(0.35)
        sh = Entrez.esummary(db="pubmed", id=",".join(pmids))
        summaries = Entrez.read(sh, validate=False)
        sh.close()

        articles = []
        for s in summaries:
            articles.append({
                "pmid": str(s.get("Id", "")),
                "title": str(s.get("Title", "")).strip(),
                "pub_date": str(s.get("PubDate", "")).strip(),
                "journal": str(s.get("Source", "")).strip(),
            })
        return articles
    except Exception:
        return []


def main() -> None:
    parser = argparse.ArgumentParser(description="Annotate filtered variants with Ensembl VEP, gnomAD SAS, ClinVar, and PubMed.")
    parser.add_argument("--input-tsv", default="results/filtered_variants.tsv", help="Input TSV from Step 2")
    parser.add_argument("--out-dir", default="results", help="Output directory")
    parser.add_argument("--email", required=True, help="Email address required by NCBI Entrez API")
    parser.add_argument("--sas-af-max", type=float, default=0.01, help="Max gnomAD SAS AF for rare missense shortlisting")
    parser.add_argument("--use-cache", action="store_true", help="Reuse cached results/vep_raw_cache.json if present")
    args = parser.parse_args()

    Entrez.email = args.email
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    variants = load_filtered_variants(Path(args.input_tsv))
    vep_results = query_vep_batch(variants, out_dir / "vep_raw_cache.json", args.use_cache)

    # Index VEP output by normalized input key
    vep_by_key = {}
    for rec in vep_results:
        parts = rec.get("input", "").split()
        if len(parts) >= 5:
            key = f"chr{parts[0]}:{parts[1]}:{parts[3].upper()}:{parts[4].upper()}"
            vep_by_key[key] = rec

    annotated = []
    shortlisted_count = 0

    for v in variants:
        vkey = v["variant_key"]
        vep_rec = vep_by_key.get(vkey, {})
        tc = pick_canonical_consequence(vep_rec)

        gene = tc.get("gene_symbol", "")
        consequence = ",".join(tc.get("consequence_terms", []))
        transcript_id = tc.get("transcript_id", "")
        hgvsc = tc.get("hgvsc", "")
        hgvsp_full = tc.get("hgvsp", "")
        hgvsp_3, hgvsp_1 = parse_hgvsp_short(hgvsp_full)
        protein_pos = tc.get("protein_start")
        amino_acids = tc.get("amino_acids", "")
        swissprot = tc.get("swissprot") or []
        uniprot_id = swissprot[0].split(".")[0] if swissprot else ""
        sift_pred = tc.get("sift_prediction", "")
        sift_score = tc.get("sift_score")
        polyphen_pred = tc.get("polyphen_prediction", "")
        polyphen_score = tc.get("polyphen_score")

        sas_af, vep_rsid, vep_clin_sig = extract_gnomad_sas_af(vep_rec, v["alt"])
        rsid_final = v["rsid"] if v["rsid"] != "." else (vep_rsid or ".")

        is_missense = "missense_variant" in consequence
        is_shortlisted = is_missense and (sas_af < args.sas_af_max)

        clinvar_info = {"clinvar_id": "", "clinvar_significance": "Skipped (common/non-missense)", "clinvar_review_status": "", "clinvar_conditions": ""}
        pubmed_articles = []

        if is_shortlisted:
            shortlisted_count += 1
            print(f"  [{shortlisted_count}] ClinVar + PubMed -> {gene} {hgvsp_3} ({vkey}, SAS AF={sas_af:.5f})")
            clinvar_info = query_clinvar(gene, hgvsp_3, rsid_final)
            pubmed_articles = query_pubmed(gene, hgvsp_3, hgvsp_1, max_pmids=5)

        annotated.append({
            "variant_key": vkey,
            "chrom": v["chrom"],
            "pos": int(v["pos"]),
            "ref": v["ref"],
            "alt": v["alt"],
            "rsid": rsid_final,
            "qual": float(v["qual"]),
            "dp": int(v["dp"]),
            "gene": gene,
            "transcript_id": transcript_id,
            "consequence": consequence,
            "hgvsc": hgvsc,
            "hgvsp": hgvsp_3,
            "hgvsp_short": hgvsp_1,
            "protein_pos": protein_pos,
            "amino_acids": amino_acids,
            "uniprot_id": uniprot_id,
            "sift_prediction": sift_pred,
            "sift_score": sift_score,
            "polyphen_prediction": polyphen_pred,
            "polyphen_score": polyphen_score,
            "gnomad_sas_af": sas_af,
            "vep_clin_sig": ";".join(vep_clin_sig),
            "shortlisted_for_3d": is_shortlisted,
            "clinvar_id": clinvar_info["clinvar_id"],
            "clinvar_significance": clinvar_info["clinvar_significance"],
            "clinvar_review_status": clinvar_info["clinvar_review_status"],
            "clinvar_conditions": clinvar_info["clinvar_conditions"],
            "pubmed_count": len(pubmed_articles),
            "pubmed_articles": pubmed_articles,
        })

    out_json = out_dir / "annotated_variants.json"
    out_tsv = out_dir / "annotated_variants.tsv"
    out_json.write_text(json.dumps(annotated, indent=2), encoding="utf-8")

    tsv_cols = [
        "variant_key", "gene", "hgvsp", "uniprot_id", "protein_pos", "consequence",
        "gnomad_sas_af", "shortlisted_for_3d", "sift_prediction", "polyphen_prediction",
        "clinvar_significance", "pubmed_count",
    ]
    with open(out_tsv, "w", encoding="utf-8", newline="") as tf:
        writer = csv.DictWriter(tf, fieldnames=tsv_cols, delimiter="\t")
        writer.writeheader()
        for row in annotated:
            writer.writerow({k: row[k] for k in tsv_cols})

    print(f"\nAnnotation complete: {len(annotated)} variants annotated, {shortlisted_count} rare missense shortlisted for Step 4.")
    print(f"Outputs written to: {out_json}, {out_tsv}")


if __name__ == "__main__":
    main()
