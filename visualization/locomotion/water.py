"""Make a self-contained comparison of the sampled water motion traces."""
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DOMAIN = ROOT/"humanities/locomotion/water"
PAGE = HERE/"water.html"
OUTPUT = ROOT/"research/runs/locomotion/water.html"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect(domain=DOMAIN):
    report = domain/"water_leaps.json"
    result = json.loads(report.read_text())
    if result["schema"] != "terluna.humanities.water-leaps/1":
        raise ValueError("Unknown water movement product")
    data = domain/"trajectories.csv"
    if result["tables"][data.name] != digest(data):
        raise ValueError("Water trajectory hash mismatch")
    rows = {}
    with data.open() as f:
        reader = csv.reader(f)
        columns = next(reader)
        for name, *values in reader:
            rows.setdefault(name, []).append([float(v) for v in values])
    return dict(columns=columns[1:], tracks=rows, runs={k: result["runs"][k] for k in rows},
                sha256={str(p.relative_to(ROOT) if p.is_relative_to(ROOT) else p.name): digest(p)
                        for p in (report, data, PAGE, Path(__file__).resolve())})


def render():
    data = json.dumps(collect(), separators=(",", ":"), allow_nan=False)
    return PAGE.read_text().replace("/*WATER*/null", data)


if __name__ == "__main__":
    text = render()
    OUTPUT.parent.mkdir(exist_ok=True, parents=True)
    OUTPUT.write_text(text)
    print(OUTPUT, digest(OUTPUT))
