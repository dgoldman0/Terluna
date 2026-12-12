"""Make a standalone side-by-side viewer of the lab's sampled strides."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation

from humanities.dance.motion_io import body_spec, load_motion

HERE = Path(__file__).resolve().parent
DOMAIN = HERE.parents[1]/"humanities/locomotion"
RUN = HERE.parents[1]/"research/runs/locomotion"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def track(path, spec, model_hash):
    motion = load_motion(path)
    meta = motion["meta"]
    if meta.get("model_sha256") != model_hash or meta["flags"]:
        raise ValueError(f"Unmatched or flagged stride {path.name}")
    side = meta["trial"]["family"] == "shuffle"
    positions = dict(zip(motion["segments"], motion["seg_pos"].transpose(1, 0, 2)))
    rotations = dict(zip(motion["segments"], motion["seg_quat"].transpose(1, 0, 2)))
    for key, pt in spec["contacts"].items():
        part = pt["segment"]
        r = Rotation.from_quat(rotations[part][:, [1, 2, 3, 0]])
        positions[key] = positions[part]+r.apply(pt["pos"])
    positions["com"] = motion["com"]
    weight = sum(s["mass_kg"] for s in spec["segments"])*meta["gravity_m_s2"]
    forces = motion["contact_force"][:, :, 2]
    names = motion["contact_names"]
    legs = [forces[:, np.char.startswith(names, s+"_")].sum(axis=1)/weight for s in "LR"]
    # Travel to screen right, also for the sidestep.
    coords = [1, 0, 2] if side else [0, 1, 2]
    return dict(sha256=sha(path), meta=meta,
                points={k: p[:, coords].round(5).tolist() for k, p in positions.items()},
                forces=np.array(legs).round(6).tolist())


def build():
    source = json.loads((DOMAIN/"results.json").read_text())
    if sha(DOMAIN/"results.csv") != source["csv_sha256"]:
        raise ValueError("Stride table does not match the study")
    spec = body_spec()
    with (DOMAIN/"results.csv").open() as f:
        tracks = {r["motion"]: track(RUN/(r["motion"]+".npz"), spec, source["model_sha256"])
                  for r in csv.DictReader(f) if r["motion"]}
    template = HERE/"viewer.html"
    data = dict(tracks=tracks, csv=source["csv_sha256"], builder=sha(Path(__file__)), template=sha(template))
    page = template.read_text().replace("/*STRIDES*/null", json.dumps(data, separators=(",", ":"), allow_nan=False))
    (RUN/"strides.html").write_text(page)


if __name__ == "__main__":
    build()
