import json
from pathlib import Path

nb = json.loads(Path(r"Frederick files/Main.ipynb").read_text(encoding="utf-8"))
out = Path("_fredrik_extract")
out.mkdir(exist_ok=True)

for i, cell in enumerate(nb["cells"]):
    src = "".join(cell.get("source", []))
    keys = (
        "Hamilton",
        "transfer",
        "TMM",
        "DBR",
        "matrix",
        "E_n",
        "gamma",
        "linewidth",
        "oscillator",
        "cavity",
        "polariton",
        "n_data",
        "areas",
        "manualWs",
        "energyR",
        "refractive",
        "epsilon",
        "g[",
        "coupling",
    )
    low = src.lower()
    keep = cell["cell_type"] == "code" and (
        i >= 20 or any(k.lower() in low for k in keys)
    )
    if keep:
        (out / f"cell_{i:03d}.py").write_text(src, encoding="utf-8")

index_lines = []
for i, cell in enumerate(nb["cells"]):
    src = "".join(cell.get("source", [])).strip().splitlines()
    first = src[0][:120] if src else ""
    index_lines.append(f"{i:03d} {cell['cell_type'][:2]} {first}")
(out / "index.txt").write_text("\n".join(index_lines), encoding="utf-8")
print("wrote", len(list(out.glob('cell_*.py'))), "cells")
