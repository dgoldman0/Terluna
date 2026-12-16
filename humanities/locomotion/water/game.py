"""Optional readback of Explore's archived Linux probe. No engine launch."""
import csv
import hashlib
from itertools import groupby
import json
from pathlib import Path
import sys

from .model import DATA, HERE

GAME = DATA["game"]


def summarize(rows):
    def feet(row):
        return float(row["feet_vs_water_m"])

    def speed(row):
        return float(row["vertical_speed_m_s"])

    peak = max(rows, key=feet)
    result = dict(peak_feet_m=feet(peak), peak_speed_m_s=max(map(speed, rows)),
                  peak_s=float(peak["s"]), kicks=int(rows[-1]["kicks"]),
                  bottom_jumps=int(rows[-1]["ground_jumps"]))
    if rows[0]["trial"].endswith("rise"):
        for name, test in (("crown", lambda row: feet(row) >= -GAME["height_m"]),
                           ("swim", lambda row: row["status"] == "swim"),
                           ("tread", lambda row: feet(row) >= -GAME["depth_m"])):
            row = next(r for r in rows if test(r))
            result[name] = dict(tick=int(row["tick"]), feet_m=feet(row), speed_m_s=speed(row))
    else:
        # First trace sample follows one physics tick. Lake begins at rest.
        start = -GAME["depth_m"] if rows[0]["trial"].endswith(("still", "hold")) else feet(rows[0])
        result["rise_m"] = round(feet(peak)-start, 7)
    return result


def extract(directory):
    for file, expected in GAME["sha256"].items():
        if hashlib.sha256((directory/file).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected archived input: {file}")
    out = {}
    for name in ("town", "coast"):
        with (directory/f"logs/{name}-jumps.csv").open() as stream:
            for trial, rows in groupby(csv.DictReader(stream), lambda row: row["trial"]):
                if trial in ("quay_stand", "landing_stand", "lake_still", "lake_hold",
                             "lake_rise", "coast_still", "coast_rise"):
                    out[trial] = summarize(list(rows))
    return out


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/media/projectspace/terluna-game")/GAME["study"]
    text = json.dumps(extract(folder), indent=2) + "\n"
    if "--check" in sys.argv[2:]:
        if text != (HERE/"game.json").read_text():
            raise SystemExit("Game summary differs")
        print("Archived probe and both traces verified. Seven trial summaries match.")
    else:
        print(text, end="")
