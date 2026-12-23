#!/usr/bin/env python3
"""
Step 4: Hybrid 3D Structural Mapping & PyMOL Rendering
  1) Primary: EBI PDBe Best Structures + RCSB PDB (mmCIF), checking auth_seq_id
     with wild-type residue verification and multi-candidate fallback.
  2) Fallback: SWISS-MODEL Repository (homology models only, excluding AlphaFold),
     flagging QMEANDisCo < 0.60.
  3) Unresolved/Disordered: explicitly marked UNRESOLVED.
"""

import argparse
import csv
import gzip
import json
import math
import os
import re
import shutil
import subprocess
import sys
import warnings

import requests
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.SASA import ShrakeRupley

warnings.filterwarnings("ignore")

# Tien et al. (2013) theoretical max ASA (Å^2)
MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}

AA_CLASS = {
    "ALA": "nonpolar", "VAL": "nonpolar", "ILE": "nonpolar", "LEU": "nonpolar",
    "MET": "nonpolar", "PHE": "aromatic", "TRP": "aromatic", "PRO": "nonpolar",
    "GLY": "nonpolar", "SER": "polar", "THR": "polar", "CYS": "polar",
    "TYR": "aromatic", "ASN": "polar", "GLN": "polar", "ASP": "neg_charged",
    "GLU": "neg_charged", "LYS": "pos_charged", "ARG": "pos_charged", "HIS": "pos_charged",
}


def parse_hgvsp(hgvsp: str):
    m = re.match(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})", hgvsp or "")
    if not m:
        return None, None, None
    return m.group(1).upper(), int(m.group(2)), m.group(3).upper()


def fetch_pdbe_best_structures(uniprot_id: str, cache: dict):
    if uniprot_id in cache:
        return cache[uniprot_id]
    url = f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{uniprot_id}"
    try:
        r = requests.get(url, timeout=20)
        data = r.json().get(uniprot_id, []) if r.status_code == 200 else []
    except Exception:
        data = []
    cache[uniprot_id] = data
    return data


def fetch_swissmodel_entries(uniprot_id: str, cache: dict):
    if uniprot_id in cache:
        return cache[uniprot_id]
    url = f"https://swissmodel.expasy.org/repository/uniprot/{uniprot_id}.json"
    try:
        r = requests.get(url, timeout=25)
        data = r.json().get("result", {}).get("structures", []) if r.status_code == 200 else []
    except Exception:
        data = []
    # Keep only true SWISS-MODEL homology templates (exclude AlphaFold/PDB)
    sm_only = [s for s in data if str(s.get("provider", "")).upper() == "SWISSMODEL"]
    cache[uniprot_id] = sm_only
    return sm_only


def download_file(url: str, dest_path: str) -> bool:
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 100:
        return True
    try:
        r = requests.get(url, timeout=30)
        if r.status_code != 200:
            return False
        content = r.content
        if content[:2] == b"\x1f\x8b":
            content = gzip.decompress(content)
        with open(dest_path, "wb") as f:
            f.write(content)
        return True
    except Exception:
        return False


def locate_residue(chain, unp_pos: int, unp_start: int, pdb_start: int, wt_aa3: str):
    """Try UniProt auth_seq_id first, then shifted offset, verifying WT amino acid."""
    candidates = [unp_pos]
    shifted = pdb_start + (unp_pos - unp_start)
    if shifted not in candidates:
        candidates.append(shifted)

    # Pass 1: exact wild-type amino acid match
    for pos in candidates:
        key = (" ", pos, " ")
        if key in chain:
            res = chain[key]
            if not wt_aa3 or res.get_resname().upper() == wt_aa3:
                return res, pos

    # Pass 2: accept exact UniProt auth_seq_id even if crystal has an engineered mutation
    key = (" ", unp_pos, " ")
    if key in chain:
        return chain[key], unp_pos

    return None, None


def compute_structural_metrics(model, target_res):
    sr = ShrakeRupley()
    sr.compute(model, level="R")
    resname = target_res.get_resname().upper()
    max_asa = MAX_ASA.get(resname, 200.0)
    rsa = round(min(getattr(target_res, "sasa", 0.0) / max_asa, 1.0), 3)
    burial_state = "BURIED" if rsa < 0.20 else "EXPOSED"

    bfactors = [a.get_bfactor() for a in target_res.get_atoms()]
    avg_bfactor = round(sum(bfactors) / len(bfactors), 3) if bfactors else None

    target_atom = target_res["CA"] if "CA" in target_res else next(iter(target_res.get_atoms()))
    nearest_lig = None
    nearest_dist = None
    skip_hets = {"HOH", "WAT", "DOD"}
    for ch in model:
        for res in ch:
            hetflag = res.id[0]
            if hetflag == " " or res.get_resname().upper() in skip_hets:
                continue
            for atom in res.get_atoms():
                dist = float(target_atom - atom)
                if nearest_dist is None or dist < nearest_dist:
                    nearest_dist = dist
                    nearest_lig = res.get_resname().upper()

    return rsa, burial_state, avg_bfactor, nearest_lig, (round(nearest_dist, 2) if nearest_dist is not None else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-json", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--max-renders", type=int, default=6)
    args = parser.parse_args()

    struct_dir = os.path.join(args.out_dir, "structures")
    render_dir = os.path.join(args.out_dir, "renders")
    os.makedirs(struct_dir, exist_ok=True)
    os.makedirs(render_dir, exist_ok=True)

    with open(args.input_json) as f:
        variants = json.load(f)

    shortlisted = [v for v in variants if v.get("shortlisted_for_3d")]
    pymol_available = shutil.which("pymol") is not None
    print(f"Mapping {len(shortlisted)} rare missense variants (PyMOL available: {pymol_available})...")

    pdbe_cache = {}
    sm_cache = {}
    mmcif_parser = MMCIFParser(QUIET=True)
    pdb_parser = PDBParser(QUIET=True)
    results = []

    for v in shortlisted:
        gene = v["gene"]
        hgvsp = v["hgvsp"]
        uniprot_id = v["uniprot_id"]
        unp_pos = int(v["protein_pos"])
        wt_aa3, _, mut_aa3 = parse_hgvsp(hgvsp)
        aa_shift = f"{AA_CLASS.get(wt_aa3, 'other')}->{AA_CLASS.get(mut_aa3, 'other')}"

        rec = {
            "variant_key": v["variant_key"],
            "gene": gene,
            "hgvsp": hgvsp,
            "uniprot_id": uniprot_id,
            "protein_pos": unp_pos,
            "clinvar_significance": v.get("clinvar_significance", ""),
            "aa_property_shift": aa_shift,
            "structure_source": "UNRESOLVED",
            "structure_id": "UNKNOWN",
            "chain_id": "",
            "mapped_resnum": None,
            "structure_file": "",
            "resolution_A": None,
            "bfactor_or_qmean": None,
            "rsa": None,
            "burial_state": "UNKNOWN",
            "nearest_ligand": "",
            "nearest_ligand_dist_A": None,
            "structural_flag": "NO_EXPERIMENTAL_OR_TEMPLATE_COVERAGE_DISORDERED",
            "render_png": "",
        }

        # 1) Primary: EBI PDBe Best Structures + RCSB mmCIF (try up to top 6 covering candidates)
        pdbe_entries = fetch_pdbe_best_structures(uniprot_id, pdbe_cache)
        covering = [
            e for e in pdbe_entries
            if e.get("unp_start") is not None and e.get("unp_end") is not None
            and int(e["unp_start"]) <= unp_pos <= int(e["unp_end"])
        ]
        covering.sort(key=lambda e: (e.get("resolution") if e.get("resolution") is not None else 99.0))

        mapped = False
        for cand in covering[:6]:
            pdb_id = cand["pdb_id"].upper()
            chain_id = cand["chain_id"]
            cif_path = os.path.join(struct_dir, f"{pdb_id}.cif")
            if not download_file(f"https://files.rcsb.org/download/{pdb_id}.cif", cif_path):
                continue
            try:
                structure = mmcif_parser.get_structure(pdb_id, cif_path)
                model = next(structure.get_models())
                if chain_id not in model:
                    continue
                chain = model[chain_id]
                res, mapped_pos = locate_residue(
                    chain, unp_pos, int(cand["unp_start"]), int(cand["start"]), wt_aa3
                )
                if res is None:
                    continue
                rsa, burial, avg_b, lig, lig_dist = compute_structural_metrics(model, res)
                rec.update({
                    "structure_source": "RCSB_PDB",
                    "structure_id": pdb_id,
                    "chain_id": chain_id,
                    "mapped_resnum": mapped_pos,
                    "structure_file": cif_path,
                    "resolution_A": cand.get("resolution"),
                    "bfactor_or_qmean": avg_b,
                    "rsa": rsa,
                    "burial_state": burial,
                    "nearest_ligand": lig or "",
                    "nearest_ligand_dist_A": lig_dist,
                    "structural_flag": "EXPERIMENTAL_STRUCTURE_OK",
                })
                mapped = True
                break
            except Exception:
                continue

        # 2) Fallback: SWISS-MODEL Repository (homology templates only)
        if not mapped:
            sm_entries = fetch_swissmodel_entries(uniprot_id, sm_cache)
            sm_cov = [
                s for s in sm_entries
                if s.get("from") is not None and s.get("to") is not None
                and int(s["from"]) <= unp_pos <= int(s["to"])
                and s.get("coordinates")
            ]
            sm_cov.sort(
                key=lambda s: float(s.get("qmeandisco_global") or s.get("qmean_avg_local_score") or 0.0),
                reverse=True,
            )
            for cand in sm_cov[:3]:
                tpl = cand.get("template", "SM")
                pdb_path = os.path.join(struct_dir, f"SM_{uniprot_id}_{cand['from']}_{cand['to']}.pdb")
                if not download_file(cand["coordinates"], pdb_path):
                    continue
                try:
                    structure = pdb_parser.get_structure(tpl, pdb_path)
                    model = next(structure.get_models())
                    found_chain = None
                    found_res = None
                    for ch in model:
                        if (" ", unp_pos, " ") in ch:
                            found_chain = ch.id
                            found_res = ch[(" ", unp_pos, " ")]
                            break
                    if found_res is None:
                        continue
                    rsa, burial, _, lig, lig_dist = compute_structural_metrics(model, found_res)
                    qmean = cand.get("qmeandisco_global") or cand.get("qmean_avg_local_score")
                    qmean = round(float(qmean), 3) if qmean is not None else None
                    flag = (
                        "LOW_CONFIDENCE_SWISSMODEL_LOOP"
                        if (qmean is not None and qmean < 0.60)
                        else "SWISSMODEL_HOMOLOGY_OK"
                    )
                    rec.update({
                        "structure_source": "SWISS_MODEL",
                        "structure_id": f"SM:{tpl}",
                        "chain_id": found_chain,
                        "mapped_resnum": unp_pos,
                        "structure_file": pdb_path,
                        "resolution_A": None,
                        "bfactor_or_qmean": qmean,
                        "rsa": rsa,
                        "burial_state": burial,
                        "nearest_ligand": lig or "",
                        "nearest_ligand_dist_A": lig_dist,
                        "structural_flag": flag,
                    })
                    mapped = True
                    break
                except Exception:
                    continue

        print(
            f"  {gene:5s} {hgvsp:12s} -> {rec['structure_source']:11s} {rec['structure_id']:10s} "
            f"| {rec['burial_state']:7s} | {rec['structural_flag']}"
        )
        results.append(rec)

    # Render top priority mapped variants in headless PyMOL
    rendered_count = 0
    if pymol_available and args.max_renders > 0:
        def priority_key(r):
            sig = (r["clinvar_significance"] or "").lower()
            if "pathogenic" in sig or "drug response" in sig:
                return 0
            if "uncertain" in sig:
                return 1
            return 2

        render_candidates = [r for r in results if r["structure_source"] != "UNRESOLVED"]
        render_candidates.sort(key=priority_key)
        for r in render_candidates[: args.max_renders]:
            safe_hgvsp = r["hgvsp"].replace(".", "_")
            out_png = os.path.join(render_dir, f"{r['gene']}_{safe_hgvsp}_{r['structure_id'].replace(':', '_')}.png")
            proc = subprocess.run(
                [
                    sys.executable,
                    os.path.join(os.path.dirname(os.path.abspath(__file__)), "render_3d.py"),
                    "--structure", r["structure_file"],
                    "--chain", r["chain_id"],
                    "--resnum", str(r["mapped_resnum"]),
                    "--out-png", out_png,
                ],
                capture_output=True,
                text=True,
            )
            if proc.returncode == 0 and os.path.exists(out_png):
                r["render_png"] = out_png
                rendered_count += 1
            else:
                sys.stderr.write(f"  [WARN] Render failed for {r['gene']} {r['hgvsp']}: {proc.stderr.strip()}\n")

    out_json = os.path.join(args.out_dir, "structural_context.json")
    out_tsv = os.path.join(args.out_dir, "structural_context.tsv")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)

    fields = [
        "variant_key", "gene", "hgvsp", "structure_source", "structure_id",
        "chain_id", "resolution_A", "bfactor_or_qmean", "rsa", "burial_state",
        "nearest_ligand", "nearest_ligand_dist_A", "structural_flag", "render_png",
    ]
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(results)

    print(f"\nStep 4 complete: {len(results)} variants processed, {rendered_count} PyMOL 3D PNGs rendered.")
    print(f"Outputs written to: {out_json}, {out_tsv}")


if __name__ == "__main__":
    main()
