"""Rebuild the prespecified cohorts from local, official public-use originals.

Individual-level intermediate output stays on this computer. Existing prior
cohort helpers are reused for NDI linkage and design variables, then the walking
question and the required complete-case mask are independently redefined here.
"""
from __future__ import annotations

import importlib.util
import json
import os
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = Path(os.environ["REPRO_WORK_DIR"]).resolve() / "primary"
ROOT.mkdir(parents=True, exist_ok=True)
LOCAL = ROOT / "local_model_inputs"
LOCAL.mkdir(exist_ok=True)
spec = importlib.util.spec_from_file_location("input_readers", SCRIPT_DIR / "input_readers.py")
core = importlib.util.module_from_spec(spec)
assert spec.loader
spec.loader.exec_module(core)


def nhis_extra(path: Path, year: int) -> pd.DataFrame:
    src = (path / "samadult.sas").read_text(encoding="latin1")
    block = re.split(r"\bINPUT\b", src, flags=re.I)[-1].split(";")[0]
    names = ["SRVY_YR", "HHX", "FMX", "FPX", "PX", "STREV", "SPECEQ"]
    fields = {}
    for n in names:
        match = re.search(r"\b" + n + r"\s+(?:\$\s*)?(\d+)\s*-\s*(\d+)", block, re.I)
        if match:
            fields[n] = tuple(map(int, match.groups()))
    assert set(names).difference({"FPX", "PX"}).issubset(fields)
    assert "FPX" in fields or "PX" in fields
    if (path / "samadult.zip").exists():
        with zipfile.ZipFile(path / "samadult.zip") as z:
            files = [n for n in z.namelist() if n.lower().endswith((".dat", ".txt"))]
            assert len(files) == 1
            with z.open(files[0]) as source:
                lines = [line.decode("ascii").rstrip("\r\n") for line in source]
    else:
        with (path / "samadult.dat").open(encoding="ascii") as source:
            lines = [line.rstrip("\r\n") for line in source]
    d = pd.DataFrame({n: [line[a-1:b].strip() for line in lines]
                      for n, (a, b) in fields.items()})
    assert d["SRVY_YR"].eq(str(year)).all()
    d["id"] = d["SRVY_YR"] + d["HHX"] + d["FMX"] + d["FPX" if "FPX" in fields else "PX"]
    assert d["id"].str.len().eq(14).all() and not d["id"].duplicated().any()
    for n in ("STREV", "SPECEQ"):
        d[n] = pd.to_numeric(d[n], errors="coerce")
    return d[["id", "STREV", "SPECEQ"]]


def nhanes(year: int, suffix: str) -> pd.DataFrame:
    d = core.nhanes_cycle(year, suffix)
    x = pd.read_sas(core.INPUTS / f"nhanes_{year}_{year+1}" / f"MCQ_{suffix}.xpt", format="xport")
    assert {"SEQN", "MCQ160F"}.issubset(x.columns) and not x["SEQN"].duplicated().any()
    x = x[["SEQN", "MCQ160F"]].rename(columns={"SEQN": "id", "MCQ160F": "stroke_raw"})
    d = d.merge(x, on="id", how="left", validate="one_to_one")
    d["stroke"] = np.select([d["stroke_raw"].eq(1), d["stroke_raw"].eq(2)], [1, 0], default=np.nan)
    direct = d["PFQ061B"]
    d["walk"] = np.select([direct.eq(1), direct.isin([2, 3, 4])], [0, 1], default=np.nan)
    d["source"] = np.select(
        [direct.eq(1), direct.isin([2, 3, 4]), direct.isna() & d["PFQ054"].eq(1),
         direct.eq(5), direct.isin([7, 9])],
        ["direct_no", "direct_difficulty", "equipment_question_skip",
         "does_not_do", "refused_or_unknown"], default="other_missing")
    d["walk_raw"] = direct
    return d


def nhis(year: int) -> pd.DataFrame:
    path = core.INPUTS / f"nhis_{year}"
    d = core.nhis_adult(path, year)
    d = d.merge(nhis_extra(path, year), on="id", how="left", validate="one_to_one", indicator="extra_join")
    assert d["extra_join"].eq("both").all()
    d["stroke"] = np.select([d["STREV"].eq(1), d["STREV"].eq(2)], [1, 0], default=np.nan)
    d["walk_raw"] = d["FLWALK"]
    d["source"] = np.select(
        [d["FLWALK"].eq(0), d["FLWALK"].isin([1, 2, 3, 4]),
         d["FLWALK"].eq(6), d["FLWALK"].isin([7, 8, 9])],
        ["direct_no", "direct_difficulty", "does_not_do", "refused_or_unknown"], default="other_missing")
    return d


def save_one(d: pd.DataFrame, name: str) -> dict:
    assert not d["id"].duplicated().any(), name
    d["model_complete"] = (d["age"].notna() & d["sex"].isin([1, 2])
                           & d["smoke"].isin([0, 1, 2]) & d["disease"].isin([0, 1])
                           & d["stroke"].isin([0, 1]) & d["weight"].gt(0)
                           & d["stratum"].notna() & d["psu"].notna())
    population = d["age"].ge(60) & d["diabetes"].isin([0, 1])
    direct = population & d["walk"].isin([0, 1])
    design = d["weight"].gt(0) & d["stratum"].notna() & d["psu"].notna()
    linked = direct & d["outcome_eligible"] & design
    valid = linked & d["event5"].isin([0, 1, 2])
    model = valid & d["model_complete"]
    flow = {"survey": name, "survey_records": int(len(d)),
            "age_60plus_dm_known": int(population.sum()),
            "direct_known_dm": int(direct.sum()),
            "positive_design_and_5y_linked": int(linked.sum()),
            "unknown_cause_within_5y": int((linked & d["event5"].eq(9)).sum()),
            "valid_cause": int(valid.sum()), "complete_model": int(model.sum()),
            "direct_unmatched_mortality": int((direct & d["mort_join"].ne("both")).sum()),
            "direct_negative_time": int((direct & d["negative_time"]).sum())}
    columns = ["id", "year", "age", "sex", "weight", "stratum", "psu", "diabetes", "walk",
               "disease", "stroke", "smoke", "event5", "boundary60", "outcome_eligible", "model_complete"]
    d.loc[design, columns].to_csv(LOCAL / f"{name}_local.csv", index=False)
    return flow


def main() -> None:
    nhanes_frames = [nhanes(year, suffix) for year, suffix in
                     [(2001, "B"), (2003, "C"), (2005, "D"), (2007, "E"),
                      (2009, "F"), (2011, "G"), (2013, "H")]]
    nhis_frames = [nhis(year) for year in range(2001, 2015)]
    flows = [save_one(pd.concat(nhanes_frames, ignore_index=True), "NHANES"),
             save_one(pd.concat(nhis_frames, ignore_index=True), "NHIS")]
    (ROOT / "02_双库流程.json").write_text(json.dumps(flows, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(flows, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
