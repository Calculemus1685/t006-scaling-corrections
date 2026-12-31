"""NMC proton table (hep-ph/9610231, Table 3a to 3d) from the LaTeX source to data/nmc_table3.csv. Needs literature/pdf/nmc96src/x/f2tab3.tex."""
import csv, re
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
rows, block = [], []
for line in (ROOT / "literature/pdf/nmc96src/x/f2tab3.tex").read_text().splitlines():
    if re.match(r"\s*0\.\d+\s*&", line):
        block.append([float(v) for v in re.sub(r"\\pm|\$|\\\\|\\hline", " ", line).replace("&", " ").split()])
    m = re.search(r"at\s+(\d+)\s*GeV", line)
    if m and block:
        rows += [[float(m.group(1))] + b for b in block]; block = []
assert not block and all(len(r) == 14 for r in rows), (len(block), {len(r) for r in rows})
with open(ROOT / "data/nmc_table3.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow("E_GeV x Q2_GeV2 y sigma_measured_b_per_GeV2 err_E_pct err_Eprime_pct err_acceptance_pct err_radiative_pct err_efficiency_pct R F2 F2_stat F2_syst".split())
    w.writerows(rows)
print({e: sum(r[0] == e for r in rows) for e in sorted({r[0] for r in rows})})
