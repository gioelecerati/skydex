"""Retrieve the pinned predecessor's data files. The exact ADQL is in the receipts.
The optional predecessor simulation additionally requires main_oop.py, see README.
"""

import hashlib, json
from pathlib import Path
import requests
import time
import numpy as np
import pandas as pd
from fetch import job
from prepare import checksum, apply

ref = "e66b4b6da796cfd86634c864531266633ad58e3a"
url = "https://raw.githubusercontent.com/jbrma/Gaia-Kinematic-Tracker/" + ref + "/"


def data_files():
    for n in ["J1124-5916", "J1809-2332", "J1809-1943", "targets"]:
        f = (
            "pulsar_targets.csv"
            if n == "targets"
            else f"pulsars/{n}/Av_profile_{n}.txt"
        )
        p = Path(f).name
        if not Path(p).exists():
            res = requests.get(url + f, timeout=40)
            res.raise_for_status()
            Path(p).write_bytes(res.content)
            time.sleep(1.2)
        print(p, hashlib.sha256(Path(p).read_text().strip().encode()).hexdigest())


def compare():
    records = pd.read_csv("selection.csv")
    for receipt in map(
        json.loads, Path("birth-queries.jsonl").read_text().splitlines()
    ):
        k = receipt["name"]
        job(k, receipt["sql"])
        p = {"restored1809": 1809, "bounded1124": 1124, "third": 1943}[k]
        name = {1809: "J1809-2332", 1124: "J1124-5916", 1943: "J1809-1943"}[p]
        f = Path(k + ".csv")
        r = pd.read_csv(f, float_precision="round_trip")
        assert r.source_id.is_unique
        s = apply(r.copy(), name)
        a = records[(records.pulsar == name) & (records.center == "earlier")].iloc[0]
        print(name, len(s), s.passed.sum(), checksum(s))
        assert (
            checksum(s) == a.rows_sha256 and checksum(s[s.passed]) == a.filtered_sha256
        )
        if p != 1943:
            rank = pd.read_csv("order%d.csv" % p).iloc[:, 0].to_numpy()
            assert np.array_equal(np.sort(rank), np.arange(len(s)))
            r = r.sort_values("source_id").iloc[rank]
            if p == 1124 or not np.array_equal(s.source_id.values, r.source_id.values):
                r.to_csv("restored%d.csv" % p, index=False)


if __name__ == "__main__":
    data_files()
    compare()
