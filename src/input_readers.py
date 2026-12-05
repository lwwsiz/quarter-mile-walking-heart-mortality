"""Linked, unweighted cohort and event counts for the pre-frozen pilot.

Run from any working directory. Only public-use NCHS records are processed;
the intermediate rows remain on this machine under local_model_inputs/.
"""
from __future__ import annotations

import os
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

INPUTS = Path(os.environ["REPRO_ORIGINAL_INPUTS"]).resolve()


def number(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


def mort(path: Path, nhis: bool) -> pd.DataFrame:
    with path.open(encoding="ascii") as f:
        lines = [line.rstrip("\r\n") for line in f]
    keys = [("id", 0, 14 if nhis else 6), ("elig", 14, 15), ("status", 15, 16),
            ("cause", 16, 19)]
    keys += [("dodq", 21, 22), ("dody", 22, 26), ("wtadj", 34, 42)] if nhis else [("month", 42, 45)]
    d = pd.DataFrame({key: [line[a:b].strip() for line in lines] for key, a, b in keys})
    for key in d.columns.drop("id"):
        d[key] = number(d[key].replace(".", ""))
    if not nhis:
        d["id"] = number(d["id"])
    assert d["id"].notna().all() and not d["id"].duplicated().any(), "mortality duplicate/missing ID"
    return d


def outcome(d: pd.DataFrame, nhis: bool) -> pd.DataFrame:
    if nhis:
        dq = 4 * (d["dody"] - d["year"]) + d["dodq"] - d["quarter"]
        d["time"] = dq * 3
        d["boundary60"] = (d["status"] == 1) & (dq == 20)
        d["negative_time"] = (d["status"] == 1) & (dq < 0)
        usable = (d["elig"] == 1) & d["status"].isin([0, 1]) & d["quarter"].isin([1, 2, 3, 4])
        usable &= ((d["status"] == 0) | ((d["status"] == 1) & dq.notna() & (dq >= 0)))
        usable &= (2019 - d["year"]) * 4 + (4 - d["quarter"]) >= 20
        within = (d["status"] == 1) & (dq <= 20) & (dq >= 0)
        d.loc[d["status"] == 0, "time"] = 60
    else:
        d["time"] = d["month"]
        d["boundary60"] = (d["status"] == 1) & (d["month"] == 60)
        d["negative_time"] = d["month"] < 0
        usable = (d["elig"] == 1) & d["status"].isin([0, 1]) & d["month"].notna() & (d["month"] >= 0)
        usable &= ((d["status"] == 1) | (d["month"] >= 60))
        within = (d["status"] == 1) & (d["month"] <= 60) & (d["month"] >= 0)
    d["outcome_eligible"] = usable.fillna(False)
    d["event5"] = np.select([within & d["cause"].eq(1), within & d["cause"].notna() & d["cause"].ne(1),
                             within & d["cause"].isna()], [1, 2, 9], default=0)
    d["death5"] = within.astype(int)
    d.loc[~d["outcome_eligible"], ["event5", "death5"]] = np.nan
    return d


def encode(d: pd.DataFrame) -> pd.DataFrame:
    d["bmi_group"] = pd.cut(d["bmi"], bins=[0,18.5,25,30,np.inf], right=False,
                            labels=["under18.5","normal18.5to25","over25to30","obese30plus"])
    d["disease"] = np.select([d["chd"].eq(1) | d["mi"].eq(1),
                              d["chd"].eq(2) & d["mi"].eq(2)], [1,0], default=np.nan)
    d["diabetes"] = np.select([d["diab"].eq(1),d["diab"].eq(2)], [1,0], default=np.nan)
    d["smoke"] = np.select([d["smkever"].eq(2), d["smkever"].eq(1) & d["smknow"].isin([1,2]),
                            d["smkever"].eq(1) & d["smknow"].eq(3)], [0,2,1], default=np.nan)
    d["model_complete"] = (d["age"].notna() & d["sex"].isin([1,2]) & d["bmi"].notna()
                           & d["smoke"].notna() & d["diabetes"].notna() & d["weight"].gt(0)
                           & d["stratum"].notna() & d["psu"].notna())
    return d


def nhanes_cycle(year: int, suffix: str) -> pd.DataFrame:
    p = INPUTS / f"nhanes_{year}_{year+1}"
    early = year == 2001
    physical = (["PFQ060B","PFQ055","PFQ048","PFQ050","PFQ056","PFQ059"] if early else
                ["PFQ061B","PFQ054","PFQ049","PFQ051","PFQ057","PFQ059"])
    columns = {"DEMO": ["SEQN","RIDAGEYR","RIAGENDR","RIDRETH1","WTINT2YR","SDMVSTRA","SDMVPSU"],
               "MCQ": ["SEQN","MCQ160C","MCQ160E"],
               "PFQ": ["SEQN"] + physical,
               "WHQ": ["SEQN","WHD010","WHD020"], "SMQ": ["SEQN","SMQ020","SMQ040"],
               "DIQ": ["SEQN","DIQ010"]}
    frames = []
    for name, needed in columns.items():
        x = pd.read_sas(p / f"{name}_{suffix}.xpt", format="xport")
        assert set(needed).issubset(x.columns) and not x["SEQN"].duplicated().any(), name
        frames.append(x[needed])
    d = frames[0]
    for x in frames[1:]:
        d = d.merge(x,on="SEQN",how="left",validate="one_to_one")
    d.rename(columns={"SEQN":"id","RIDAGEYR":"age","RIAGENDR":"sex","RIDRETH1":"race",
                      "WTINT2YR":"weight","SDMVSTRA":"stratum","SDMVPSU":"psu",
                      "MCQ160C":"chd","MCQ160E":"mi","SMQ020":"smkever","SMQ040":"smknow",
                      "DIQ010":"diab"},inplace=True)
    m = mort(p / f"NHANES_{year}_{year+1}_MORT_2019_PUBLIC.dat",False)
    d = d.merge(m,on="id",how="left",validate="one_to_one",indicator="mort_join")
    d["year"] = year
    ht = d["WHD010"].where(d["WHD010"].gt(0) & ~d["WHD010"].isin([7777,9999]))
    wt = d["WHD020"].where(d["WHD020"].gt(0) & ~d["WHD020"].isin([7777,9999]))
    d["bmi"] = wt * 0.45359237 / (ht * 0.0254) ** 2
    if early:
        d.rename(columns={"PFQ060B":"PFQ061B","PFQ055":"PFQ054","PFQ048":"PFQ049",
                          "PFQ050":"PFQ051","PFQ056":"PFQ057"},inplace=True)
    d["walk_source"] = "unknown"
    d.loc[d["PFQ061B"].eq(1),"walk_source"] = "direct_no"
    d.loc[d["PFQ061B"].isin([2,3,4]),"walk_source"] = "direct_difficulty"
    d.loc[d["PFQ061B"].isna() & d["PFQ054"].eq(1),"walk_source"] = "equipment_difficulty"
    no = d["PFQ061B"].isna() & d["age"].between(50,59) & (not early)
    for c in ["PFQ049","PFQ051","PFQ054","PFQ057","PFQ059"]:
        no &= d[c].eq(2)
    d.loc[no,"walk_source"] = "all_activity_no_skip"
    d["walk"] = d["walk_source"].map({"direct_no":0,"all_activity_no_skip":0,
                                       "direct_difficulty":1,"equipment_difficulty":1})
    d["walk_detail"] = d["walk_source"]
    return encode(outcome(d,False))


def nhis_adult(path: Path, year: int) -> pd.DataFrame:
    sas = (path / "samadult.sas").read_text(encoding="latin1")
    input_block = re.split(r"\bINPUT\b",sas,flags=re.I)[-1].split(";")[0]
    names = ["SRVY_YR","HHX","FMX","FPX","PX","INTV_QRT","AGE_P","SEX","STRAT_P","PSU_P","STRATUM","PSU",
             "CHDEV","MIEV","DIBEV","FLWALK","SMKEV","SMKNOW","BMI","HISPAN_I","RACERPI2"]
    fields = {}
    for n in names:
        match = re.search(r"\b"+n+r"\s+(?:\$\s*)?(\d+)\s*-\s*(\d+)(?:\s+\.(\d+))?",input_block,re.I)
        if match:
            fields[n] = tuple(int(z) if z is not None else 0 for z in match.groups())
    required = set(names) - {"FPX","PX","HISPAN_I","RACERPI2","STRAT_P","PSU_P","STRATUM","PSU"}
    if year == 2004:
        required -= {"AGE_P","SEX","INTV_QRT"}
    assert required.issubset(fields) and ("FPX" in fields or "PX" in fields), sorted(required-set(fields))
    if year != 2004:
        assert ({"STRAT_P","PSU_P"}.issubset(fields) if year >= 2006 else {"STRATUM","PSU"}.issubset(fields)), "design fields"
    if (path / "samadult.zip").exists():
        with zipfile.ZipFile(path / "samadult.zip") as z:
            files = [x for x in z.namelist() if x.lower().endswith((".dat",".txt"))]
            assert len(files) == 1, files
            with z.open(files[0]) as fh:
                lines = [x.decode("ascii").rstrip("\r\n") for x in fh]
    else:
        with (path / "samadult.dat").open(encoding="ascii") as fh:
            lines = [x.rstrip("\r\n") for x in fh]
    d = pd.DataFrame({n:[line[a-1:b].strip() for line in lines] for n,(a,b,_) in fields.items()})
    d["id"] = d["SRVY_YR"] + d["HHX"] + d["FMX"] + d["FPX" if "FPX" in d else "PX"]
    assert d["id"].str.len().eq(14).all() and not d["id"].duplicated().any(), "NHIS ID"
    if year == 2004:
        def auxiliary(stem: str, needed: list[str]) -> pd.DataFrame:
            source=(path / f"{stem}.sas").read_text(encoding="latin1")
            block=re.split(r"\bINPUT\b",source,flags=re.I)[-1].split(";")[0]
            loc={}
            for col in needed:
                m=re.search(r"\b"+col+r"\s+(?:\$\s*)?(\d+)\s*-\s*(\d+)",block,re.I)
                assert m, f"2004 {stem}: missing {col}"
                loc[col]=tuple(map(int,m.groups()))
            with zipfile.ZipFile(path / f"{stem}.zip") as z:
                files=[n for n in z.namelist() if n.lower().endswith((".dat",".txt"))]
                assert len(files)==1
                with z.open(files[0]) as fh: raw=[x.decode("ascii").rstrip("\r\n") for x in fh]
            return pd.DataFrame({col:[row[a-1:b].strip() for row in raw] for col,(a,b) in loc.items()})
        person=auxiliary("personsx",["SRVY_YR","HHX","FMX","FPX","AGE_P","SEX","STRATUM","PSU"])
        person["id"]=person["SRVY_YR"]+person["HHX"]+person["FMX"]+person["FPX"]
        assert not person["id"].duplicated().any(), "2004 duplicate person keys"
        d=d.merge(person[["id","AGE_P","SEX","STRATUM","PSU"]],on="id",how="left",validate="one_to_one",indicator="person_join")
        assert d["person_join"].eq("both").all(), "2004 unmatched person"
        house=auxiliary("househld",["SRVY_YR","HHX","INTV_QRT"])
        house["houseid"]=house["SRVY_YR"]+house["HHX"]
        assert not house["houseid"].duplicated().any(), "2004 duplicate household keys"
        d["houseid"]=d["SRVY_YR"]+d["HHX"]
        d=d.merge(house[["houseid","INTV_QRT"]],on="houseid",how="left",validate="many_to_one",indicator="house_join")
        assert d["house_join"].eq("both").all(), "2004 unmatched household"
        for col in ["AGE_P","SEX","INTV_QRT","STRATUM","PSU"]: d[col]=number(d[col])
    for n, (_,_,decimals) in fields.items():
        if n not in ["SRVY_YR","HHX","FMX","FPX","PX"]:
            d[n] = number(d[n]) / (10**decimals)
    d["year"] = year
    assert d["SRVY_YR"].eq(str(year)).all(), "year mismatch"
    strata, psu = ("STRAT_P","PSU_P") if year >= 2006 else ("STRATUM","PSU")
    d.rename(columns={"INTV_QRT":"quarter","AGE_P":"age","SEX":"sex",strata:"stratum",
                      psu:"psu","CHDEV":"chd","MIEV":"mi","DIBEV":"diab",
                      "SMKEV":"smkever","SMKNOW":"smknow"},inplace=True)
    d["bmi"] = d["BMI"].where(d["BMI"].gt(0) & d["BMI"].ne(99.99))
    d["walk"] = np.select([d["FLWALK"].eq(0),d["FLWALK"].isin([1,2,3,4])],[0,1],default=np.nan)
    d["walk_source"] = np.select([d["walk"].eq(0),d["walk"].eq(1)],["direct_no","direct_difficulty"],default="unknown")
    d["walk_detail"] = d["FLWALK"].map({0:"no_difficulty",1:"little",2:"somewhat",3:"very",4:"unable"}).fillna("unknown")
    m = mort(path / f"NHIS_{year}_MORT_2019_PUBLIC.dat",True)
    d = d.merge(m,on="id",how="left",validate="one_to_one",indicator="mort_join")
    d["weight"] = d["wtadj"]
    return encode(outcome(d,True))
