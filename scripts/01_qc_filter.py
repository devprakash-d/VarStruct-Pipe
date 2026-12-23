#!/usr/bin/env python3
"""
Step 2 (VarStruct-Pipe): VCF Quality Filtering, Multi-Allelic Splitting, and QC Audit Logging.
"""

import argparse
import csv
import json
from pathlib import Path


def parse_info(info_str: str) -> dict:
    """Parse semicolon-delimited VCF INFO field into a dictionary."""
    parsed = {}
    for item in info_str.split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            parsed[key] = val
    return parsed


def extract_dp(info_dict: dict, fmt_str: str, sample_str: str) -> int:
    """Extract read depth (DP) from INFO, falling back to FORMAT/SAMPLE if needed."""
    if "DP" in info_dict and info_dict["DP"] != ".":
        return int(info_dict["DP"])
    fmt_keys = fmt_str.split(":")
    sample_vals = sample_str.split(":")
    if "DP" in fmt_keys:
        idx = fmt_keys.index("DP")
        if idx < len(sample_vals) and sample_vals[idx] != ".":
            return int(sample_vals[idx])
    return 0


def evaluate_qc(qual: float, dp: int, min_qual: float, min_dp: int) -> tuple[bool, str | None]:
    """Return (passed, fail_reason). Uses strict '<' so exact thresholds pass."""
    low_qual = qual < min_qual
    low_dp = dp < min_dp
    if low_qual and low_dp:
        return False, "QUAL_AND_DP_BELOW_THRESHOLD"
    if low_qual:
        return False, "QUAL_BELOW_THRESHOLD"
    if low_dp:
        return False, "DP_BELOW_THRESHOLD"
    return True, None


def standardize_chrom(chrom: str) -> str:
    """Ensure consistent 'chr' prefix for GRCh38 coordinates."""
    chrom = chrom.strip()
    return chrom if chrom.startswith("chr") else f"chr{chrom}"


def main() -> None:
    parser = argparse.ArgumentParser(description="Filter VCF by QUAL/DP and split multi-allelic sites.")
    parser.add_argument("--vcf", required=True, help="Input GRCh38 VCF file")
    parser.add_argument("--out-dir", default="results", help="Output directory")
    parser.add_argument("--min-qual", type=float, default=30.0, help="Minimum QUAL threshold (default: 30.0)")
    parser.add_argument("--min-dp", type=int, default=10, help="Minimum DP threshold (default: 10)")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    out_vcf = out_dir / "filtered_normalized.vcf"
    out_tsv = out_dir / "filtered_variants.tsv"
    out_metrics = out_dir / "qc_metrics.json"

    header_lines = []
    passed_vcf_rows = []
    passed_tsv_rows = []
    dropped_records = []

    raw_records = 0
    total_raw_alleles = 0
    passed_records = 0
    multi_allelic_records = 0

    with open(args.vcf, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                header_lines.append(line)
                continue

            raw_records += 1
            cols = line.split("\t")
            if len(cols) < 10:
                raise ValueError(f"Malformed VCF line (expected 10 columns, got {len(cols)}): {line}")

            chrom = standardize_chrom(cols[0])
            pos = int(cols[1])
            rsid = cols[2]
            ref = cols[3].upper()
            alts = [a.strip().upper() for a in cols[4].split(",")]
            qual = 0.0 if cols[5] == "." else float(cols[5])
            flt = cols[6]
            info_dict = parse_info(cols[7])
            fmt_str = cols[8]
            sample_str = cols[9]

            dp = extract_dp(info_dict, fmt_str, sample_str)
            total_raw_alleles += len(alts)
            is_multi = len(alts) > 1
            if is_multi:
                multi_allelic_records += 1

            passed, reason = evaluate_qc(qual, dp, args.min_qual, args.min_dp)
            if not passed:
                dropped_records.append({
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": cols[4],
                    "qual": qual,
                    "dp": dp,
                    "original_filter": flt,
                    "fail_reason": reason,
                })
                continue

            passed_records += 1
            af_list = info_dict.get("AF", ".").split(",")
            mq = info_dict.get("MQ", ".")

            # Split multi-allelic records into one normalized bi-allelic row per ALT
            for idx, alt in enumerate(alts):
                allele_af = af_list[idx] if idx < len(af_list) else "."
                variant_key = f"{chrom}:{pos}:{ref}:{alt}"
                new_info = f"DP={dp};AF={allele_af};MQ={mq}"

                passed_vcf_rows.append(
                    "\t".join([chrom, str(pos), rsid, ref, alt, f"{qual:.1f}", "PASS", new_info, fmt_str, sample_str])
                )
                passed_tsv_rows.append({
                    "variant_key": variant_key,
                    "chrom": chrom,
                    "pos": pos,
                    "rsid": rsid,
                    "ref": ref,
                    "alt": alt,
                    "qual": qual,
                    "dp": dp,
                    "af": allele_af,
                    "from_multiallelic": is_multi,
                })

    # 1. Write normalized passing VCF
    with open(out_vcf, "w", encoding="utf-8") as vf:
        for h in header_lines:
            vf.write(h + "\n")
        for r in passed_vcf_rows:
            vf.write(r + "\n")

    # 2. Write clean TSV for downstream VEP / SQLite scripts
    tsv_fields = ["variant_key", "chrom", "pos", "rsid", "ref", "alt", "qual", "dp", "af", "from_multiallelic"]
    with open(out_tsv, "w", encoding="utf-8", newline="") as tf:
        writer = csv.DictWriter(tf, fieldnames=tsv_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(passed_tsv_rows)

    # 3. Write structured QC audit log
    metrics = {
        "input_vcf": str(args.vcf),
        "thresholds": {"min_qual": args.min_qual, "min_dp": args.min_dp},
        "counts": {
            "raw_vcf_records": raw_records,
            "total_raw_alleles": total_raw_alleles,
            "multi_allelic_records": multi_allelic_records,
            "qc_passed_records": passed_records,
            "qc_passed_alleles": len(passed_tsv_rows),
            "qc_failed_records": len(dropped_records),
        },
        "dropped_records": dropped_records,
    }
    with open(out_metrics, "w", encoding="utf-8") as mf:
        json.dump(metrics, mf, indent=2)

    print(f"QC complete: {raw_records} raw records -> {passed_records} passed records ({len(passed_tsv_rows)} normalized alleles), {len(dropped_records)} dropped.")
    print(f"Outputs written to: {out_vcf}, {out_tsv}, {out_metrics}")


if __name__ == "__main__":
    main()
