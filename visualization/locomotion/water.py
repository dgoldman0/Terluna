"""Make a self-contained comparison of the sampled water motion traces."""
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DOMAIN = ROOT/"humanities/locomotion/water"
PAGE = HERE/"water.html"
EARTH_PAGE = HERE/"earth.html"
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


def collect_earth(domain=DOMAIN):
    report = domain/"earth_trials.json"
    r = json.loads(report.read_text())
    if r["schema"] != "terluna.humanities.water-earth/1":
        raise ValueError("Unknown Earth trial product")
    data = domain/"earth_motion.csv"
    if r["tables"][data.name] != digest(data):
        raise ValueError("Earth trajectory hash mismatch")
    tracks = {}
    with data.open() as f:
        reader = csv.reader(f)
        header = next(reader)
        for name, *values in reader:
            tracks.setdefault(name, []).append([float(v) for v in values])
    return dict(columns=header[1:], tracks=tracks, series=r["series"], keeper=r["goalkeeper"],
                primary=r["primary"], original=r["controls"]["original_height_fit"],
                sha256={str(p.relative_to(ROOT) if p.is_relative_to(ROOT) else p.name): digest(p)
                        for p in (report, data, EARTH_PAGE, Path(__file__).resolve())})


def render_earth():
    blob = json.dumps(collect_earth(), separators=(",", ":"), allow_nan=False)
    return EARTH_PAGE.read_text().replace("/*EARTH*/null", blob)


if __name__ == "__main__":
    OUTPUT.parent.mkdir(exist_ok=True, parents=True)
    for path, make_page in ((OUTPUT, render), (OUTPUT.with_name("earth.html"), render_earth)):
        path.write_text(make_page())
        print(path, digest(path))
