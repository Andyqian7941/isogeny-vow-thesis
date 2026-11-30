"""Print the five data rows of the illustrative-grid table from its archived CSV."""
import csv
import io
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = "b9bb7f5:numerical/indexed_vow_dp64.csv"
archive = subprocess.check_output(["git", "show", SNAPSHOT], cwd=ROOT, text=True)
work = {
    (row["method"], row["L2"], row["log2S"], row["mode"]): float(row["log2work"])
    for row in csv.DictReader(io.StringIO(archive))
}
methods = [
    ("coarse", "Coarse"),
    ("averaged", "Averaged, full extraction"),
    ("batched", "Batched, full extraction"),
    ("indexed", "Indexed"),
    ("batched_indexed", "Batched indexed"),
]
for method, label in methods:
    cells = [
        f"{work[method, length, budget, proxy]:.2f}"
        for length, budget in [("384", "75"), ("512", "96")]
        for proxy in ["optimistic", "conservative"]
    ]
    print(" & ".join([label, *cells]) + r"\\")
