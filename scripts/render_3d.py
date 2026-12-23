#!/usr/bin/env python3
"""Headless Open-Source PyMOL 3D variant renderer using a generated .pml script."""

import argparse
import os
import subprocess
import sys
import tempfile


def render_variant(structure_path: str, chain_id: str, resnum: int, out_png: str) -> bool:
    abs_struct = os.path.abspath(structure_path)
    abs_png = os.path.abspath(out_png)
    os.makedirs(os.path.dirname(abs_png), exist_ok=True)

    pml_script = f"""
load {abs_struct}, prot
bg_color white
set ray_opaque_background, on
set antialias, 2
set cartoon_fancy_helices, 1
hide everything
show cartoon, prot
color gray80, prot

select mut_res, chain {chain_id} and resi {resnum}
show sticks, mut_res
color red, mut_res
show spheres, mut_res and name CA
set sphere_scale, 0.35, mut_res and name CA

select nearby, byres (mut_res around 5.0) and not mut_res and polymer.protein
show sticks, nearby
color marine, nearby

select org_lig, organic
show sticks, org_lig
color orange, org_lig

select ions, inorganic
show spheres, ions
set sphere_scale, 0.45, ions
color yellow, ions

orient mut_res
zoom mut_res, 10
ray 1000, 800
png {abs_png}, dpi=150
quit
""".strip()

    with tempfile.NamedTemporaryFile(mode="w", suffix=".pml", delete=False) as tf:
        tf.write(pml_script + "\n")
        pml_path = tf.name

    try:
        proc = subprocess.run(
            ["pymol", "-cq", pml_path],
            capture_output=True,
            text=True,
            timeout=120,
        )
        if proc.returncode != 0 or not os.path.exists(abs_png):
            sys.stderr.write(
                f"[PyMOL WARN] Failed to render {abs_png} (rc={proc.returncode})\n"
                f"{proc.stderr.strip()}\n"
            )
            return False
        return True
    finally:
        if os.path.exists(pml_path):
            os.remove(pml_path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--structure", required=True)
    parser.add_argument("--chain", required=True)
    parser.add_argument("--resnum", type=int, required=True)
    parser.add_argument("--out-png", required=True)
    args = parser.parse_args()

    ok = render_variant(args.structure, args.chain, args.resnum, args.out_png)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
