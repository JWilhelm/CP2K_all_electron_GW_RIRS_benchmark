"""Table of all test cases: band gaps and the parts of the exchange self-energy from the CP2K outputs.

Usage: python3 scripts/make_table.py  (run in the top folder of this repository)
"""
import glob
import os
import re

MATERIALS = ["AlAs", "AlSb", "AlN", "CdSe", "CdTe", "NaCl", "ZnSe", "ZnTe"]
# G0W0@PBE band gaps (eV) of VASP (plane waves, PAW), Varrassi et al. 2025, Supporting Information
VASP = {"AlAs": "2.36 / 3.06", "AlSb": "1.88 / 2.56", "AlN": "6.07", "CdSe": "1.71",
        "CdTe": "1.68", "NaCl": "9.27", "ZnSe": "2.65", "ZnTe": "2.33"}


def last_value(text, label):
    """Last number on the last line that contains label."""
    lines = [line for line in text.splitlines() if label in line]
    return float(lines[-1].split()[-1]) if lines else None


def gaps(path):
    if not os.path.exists(path):
        return "not run", "not run"
    text = open(path, encoding="utf-8", errors="replace").read()
    if "PROGRAM ENDED" not in text:
        return "not finished", "not finished"
    out = []
    for kind in ("indirect", "direct"):
        out.append((last_value(text, f"SCF {kind} band gap (eV)"),
                    last_value(text, f"G0W0 {kind} band gap (eV)")))
    return out


def fmt(pair):
    ind, direct = pair
    if ind is None:
        return "-"
    return f"{ind:.3f}" if abs(ind - direct) < 5e-4 else f"{ind:.3f} / {direct:.3f}"


rows = ["| material | PBE gap all-electron (eV) | G0W0 gap all-electron (eV) | G0W0 gap GTH pseudopotential (eV) | G0W0 gap VASP (eV) |",
        "|---|---|---|---|---|"]
def column(result, index):
    """Formatted gap (index 0: PBE, 1: G0W0) of a gaps() result, or its status text."""
    if isinstance(result, tuple):
        return result[0]
    return fmt((result[0][index], result[1][index]))


for m in MATERIALS:
    ae = gaps(f"all_electron_12x12x12/{m}/gw.out")
    gth = gaps(f"gth_pseudopotential_12x12x12/{m}/gw.out")
    rows.append(f"| {m} | {column(ae, 0)} | {column(ae, 1)} | {column(gth, 1)} | {VASP[m]} |")
print("\n".join(rows))

print("\nParts of the exchange self-energy of the steep functions, VBM / CBM at Γ (eV):\n")
labels = ["one-centre", "(ĝ\\|ĝ)", "2Re(ρᵛ\\|ĝ)", "q → 0 head"]
print("| material | " + " | ".join(labels) + " |")
print("|---|" + "---|" * len(labels))
for m in MATERIALS:
    path = f"all_electron_12x12x12/{m}/gw.out"
    if not os.path.exists(path):
        continue
    text = open(path, encoding="utf-8", errors="replace").read()
    cells = []
    for lab in labels:
        lines = [l for l in text.splitlines() if "Σˣ steep functions, " + lab in l]
        cells.append(" / ".join(lines[-1].split()[-2:]) if lines else "-")
    print(f"| {m} | " + " | ".join(cells) + " |")

print("\nLiH, input of the regression test on Γ-centred k meshes:\n")
print("| k mesh | G0W0 gap (eV) |")
print("|---|---|")
for path in sorted(glob.glob("lih_k_meshes/k*/lih.out")):
    text = open(path, encoding="utf-8", errors="replace").read()
    n = re.search(r"k(\d)", path).group(1)
    print(f"| {n}x{n}x{n} | {fmt((last_value(text, 'G0W0 indirect band gap (eV)'), last_value(text, 'G0W0 direct band gap (eV)')))} |")
