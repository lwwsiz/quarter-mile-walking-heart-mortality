"""Rebuild approved common prediction domain; person rows stay on this computer.

Uses frozen original design rows and re-reads publicly released supplement files.
All stdout and aggregate artifacts contain only counts or definitions, never IDs.
"""
from __future__ import annotations

import hashlib
import os
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

STAGE = Path(os.environ['REPRO_WORK_DIR']).resolve() / 'stage1'
TOPIC = Path(os.environ['REPRO_WORK_DIR']).resolve() / 'primary'
ORIGINAL = Path(os.environ['REPRO_ORIGINAL_INPUTS']).resolve()
EXTRA = Path(os.environ['REPRO_EXTRA_INPUTS']).resolve()
LOCAL = STAGE / 'local'
AGG = STAGE / 'aggregates'
QA = STAGE / 'qa'
CYCLES = [(2001, 'B'), (2003, 'C'), (2005, 'D'), (2007, 'E'),
          (2009, 'F'), (2011, 'G'), (2013, 'H')]


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def fields(sas_path: Path, wanted: list[str]) -> dict[str, tuple[int, int, int]]:
    src = sas_path.read_text(encoding='latin1')
    block = re.split(r'\bINPUT\b', src, flags=re.I)[-1].split(';')[0]
    found = {}
    for name in wanted:
        m = re.search(r'\b' + re.escape(name) + r'\s+(?:\$\s*)?(\d+)\s*-\s*(\d+)(?:\s+\.(\d+))?', block, re.I)
        if m:
            found[name] = tuple(int(x) if x else 0 for x in m.groups())
    return found


def nhis_extract(path: Path, stem: str, names: list[str], required: list[str]) -> tuple[pd.DataFrame, dict]:
    loc = fields(path / f'{stem}.sas', names)
    missing = sorted(set(required) - set(loc))
    if missing:
        raise ValueError(f'{path.name}/{stem} missing required fields: {missing}')
    data_path = path / f'{stem}.zip'
    if data_path.exists():
        with zipfile.ZipFile(data_path) as z:
            members = [n for n in z.namelist() if n.lower().endswith(('.dat', '.txt'))]
            if len(members) != 1:
                raise ValueError(f'{path.name}/{stem}: unexpected archive layout')
            with z.open(members[0]) as f:
                lines = [line.decode('ascii').rstrip('\r\n') for line in f]
    else:
        with (path / f'{stem}.dat').open(encoding='ascii') as f:
            lines = [line.rstrip('\r\n') for line in f]
    d = pd.DataFrame({n: [line[a-1:b].strip() for line in lines]
                      for n, (a, b, _) in loc.items()})
    for n, (_, _, dec) in loc.items():
        if n not in {'SRVY_YR', 'HHX', 'FMX', 'FPX', 'PX'}:
            d[n] = pd.to_numeric(d[n], errors='coerce') / (10 ** dec)
    return d, {k: list(v) for k, v in loc.items()}


def person_id(d: pd.DataFrame) -> pd.Series:
    suffix = 'FPX' if 'FPX' in d else 'PX'
    pieces = ['SRVY_YR', 'HHX', 'FMX', suffix]
    expected = [4, 6, 2, 2]
    for name, size in zip(pieces, expected):
        if not d[name].str.len().eq(size).all():
            raise ValueError(f'Incorrect {name} fixed-width key; not padding or printing identifiers')
    ids = d[pieces[0]] + d[pieces[1]] + d[pieces[2]] + d[pieces[3]]
    if ids.duplicated().any():
        raise ValueError('Repeated NHIS keys in source')
    return ids


def binary_yn(x: pd.Series) -> pd.Series:
    return pd.Series(np.select([x.eq(1), x.eq(2)], [1., 0.], default=np.nan), index=x.index)


def nhis_question(x: pd.Series) -> pd.Series:
    return pd.Series(np.select([x.eq(0), x.isin([1, 2, 3, 4])], [0., 1.], default=np.nan), index=x.index)


def nhanes_question(x: pd.Series) -> pd.Series:
    return pd.Series(np.select([x.eq(1), x.isin([2, 3, 4])], [0., 1.], default=np.nan), index=x.index)


def interview_bmi(ht: pd.Series, wt: pd.Series) -> pd.Series:
    h = ht.where(ht.gt(0) & ~ht.isin([7777, 9999]))
    w = wt.where(wt.gt(0) & ~wt.isin([7777, 9999]))
    return w * 0.45359237 / (h * 0.0254) ** 2


def xpt(path: Path, required: list[str]) -> pd.DataFrame:
    d = pd.read_sas(path, format='xport')
    if not set(required).issubset(d.columns) or d['SEQN'].duplicated().any():
        raise ValueError(f'Invalid XPT variables or duplicate keys: {path.name}')
    return d[required].rename(columns={'SEQN': 'id'})


def merge_one(d: pd.DataFrame, rhs: pd.DataFrame, label: str, require_all: bool) -> tuple[pd.DataFrame, int]:
    if rhs['id'].isna().any() or rhs['id'].duplicated().any():
        raise ValueError(f'Duplicate/missing merge key: {label}')
    d = d.merge(rhs, on='id', how='left', validate='one_to_one', indicator='_joined')
    missing = int(d['_joined'].ne('both').sum())
    if require_all and missing:
        raise ValueError(f'{label} source unmatched rows: {missing}')
    return d.drop(columns='_joined'), missing


def mortality(path: Path, nhis: bool) -> pd.DataFrame:
    with path.open(encoding='ascii') as f:
        lines = [line.rstrip('\r\n') for line in f]
    specs = [('id', 0, 14 if nhis else 6), ('elig', 14, 15), ('status', 15, 16), ('cause', 16, 19)]
    specs += [('dodq', 21, 22), ('dody', 22, 26), ('wtadj', 34, 42)] if nhis else [('month', 42, 45)]
    d = pd.DataFrame({key: [line[a:b].strip() for line in lines] for key, a, b in specs})
    for c in d.columns.drop('id'):
        d[c] = pd.to_numeric(d[c].replace('.', ''), errors='coerce')
    if not nhis:
        d['id'] = pd.to_numeric(d['id'], errors='raise')
    if d['id'].duplicated().any() or d['id'].isna().any():
        raise ValueError('Invalid mortality merge key')
    return d


def construct_nhanes(base: pd.DataFrame) -> tuple[pd.DataFrame, list[dict]]:
    out, audits = [], []
    for year, suffix in CYCLES:
        d = base.loc[base['year'].eq(year)].copy()
        folder = ORIGINAL / f'nhanes_{year}_{year+1}'
        d['id'] = pd.to_numeric(d['id'], errors='raise')
        pre = 'PFQ055' if year == 2001 else 'PFQ054'
        qb = 'PFQ060B' if year == 2001 else 'PFQ061B'
        qc = 'PFQ060C' if year == 2001 else 'PFQ061C'
        sources = [
            (folder / f'PFQ_{suffix}.xpt', ['SEQN', pre, qb, qc]),
            (folder / f'WHQ_{suffix}.xpt', ['SEQN', 'WHD010', 'WHD020']),
            (folder / f'DIQ_{suffix}.xpt', ['SEQN', 'DIQ050']),
            (EXTRA / f'HUQ_{suffix}.xpt', ['SEQN', 'HUQ010']),
            (EXTRA / f'BPQ_{suffix}.xpt', ['SEQN', 'BPQ020']),
        ]
        misses = {}
        for src, cols in sources:
            d, n = merge_one(d, xpt(src, cols), src.name, False)
            misses[src.name] = n
        demo = pd.read_sas(folder / f'DEMO_{suffix}.xpt', format='xport')
        if 'SIAPROXY' in demo:
            z = demo[['SEQN', 'SIAPROXY']].rename(columns={'SEQN': 'id', 'SIAPROXY': 'proxy_raw'})
            d, _ = merge_one(d, z, 'NHANES DEMO proxy', True)
        else:
            d['proxy_raw'] = np.nan
        m = mortality(folder / f'NHANES_{year}_{year+1}_MORT_2019_PUBLIC.dat', False)
        d, unmatched = merge_one(d, m, 'NHANES mortality', False)
        d['stairs'] = nhanes_question(d[qc])
        walk_new = nhanes_question(d[qb])
        if not (d['walk'].fillna(-999).eq(walk_new.fillna(-999))).all():
            raise ValueError(f'NHANES {year} walking differs from frozen input')
        d['health'] = d['HUQ010'].where(d['HUQ010'].isin([1, 2, 3, 4, 5]))
        d['hypertension'] = binary_yn(d['BPQ020'])
        d['insulin'] = binary_yn(d['DIQ050'])
        d['bmi'] = interview_bmi(d['WHD010'], d['WHD020'])
        # Cycle is retained after the target-domain observed-time audit; 1 is
        # operational retention, not proof of individual administrative potential.
        # Exact NHANES interview dates are unavailable in public-use files.
        d['admin_eligible'] = 1
        d['design_period'] = f'{year}-{year+1}'
        d['weight'] = d['weight'] / 7
        skipped = d[pre].eq(1)
        audits.append({'year': year, 'design_rows': len(d), 'source_unmatched': misses,
                       'mortality_unmatched': unmatched,
                       'pre_skip_b_answered': int((skipped & d[qb].notna()).sum()),
                       'pre_skip_c_answered': int((skipped & d[qc].notna()).sum()),
                       'eligible_alive_less_than_60m': int((d['elig'].eq(1) & d['status'].eq(0) & d['month'].lt(60)).sum()),
                       'proxy_field_available': bool('SIAPROXY' in demo)})
        d['survey'] = 'NHANES'
        out.append(d)
    return pd.concat(out, ignore_index=True), audits


def construct_nhis(base: pd.DataFrame) -> tuple[pd.DataFrame, list[dict]]:
    out, audits = [], []
    for year in range(2001, 2015):
        d = base.loc[base['year'].eq(year)].copy()
        d['id'] = d['id'].astype('string')
        path = ORIGINAL / f'nhis_{year}'
        personpath = EXTRA / f'nhis_{year}'
        adult_names = ['SRVY_YR', 'HHX', 'FMX', 'FPX', 'PX', 'FLCLIMB', 'HYPEV', 'INSLN', 'BMI', 'PROXYSA', 'PROX1', 'DIBAGE', 'DIFAGE2']
        adult, aloc = nhis_extract(path, 'samadult', adult_names, ['SRVY_YR', 'HHX', 'FMX', 'FLCLIMB', 'HYPEV', 'INSLN', 'BMI', 'PROXYSA', 'DIBAGE', 'DIFAGE2'])
        adult['id'] = person_id(adult)
        adult = adult.drop(columns=[c for c in ['SRVY_YR', 'HHX', 'FMX', 'FPX', 'PX'] if c in adult])
        d, _ = merge_one(d, adult, f'NHIS {year} adult', True)
        pnames = ['SRVY_YR', 'HHX', 'FMX', 'FPX', 'PX', 'PHSTAT', 'INTV_QRT', 'FM_RESP']
        person, ploc = nhis_extract(personpath, 'personsx', pnames, ['SRVY_YR', 'HHX', 'FMX', 'PHSTAT'])
        person['id'] = person_id(person)
        person_num = pd.to_numeric(person['FPX' if 'FPX' in person else 'PX'], errors='coerce')
        if 'FM_RESP' in person:
            r = person['FM_RESP']
            person['family_respondent_relation'] = np.select([r.between(1, 30) & r.eq(person_num), r.between(1, 30) & r.ne(person_num)], [1., 2.], default=np.nan)
        else:
            person['family_respondent_relation'] = np.nan
        if 'INTV_QRT' not in person:
            # Household source contains the interview quarter in 2004.
            h, hloc = nhis_extract(path, 'househld', ['SRVY_YR', 'HHX', 'INTV_QRT'], ['SRVY_YR', 'HHX', 'INTV_QRT'])
            h['houseid'] = h['SRVY_YR'] + h['HHX']
            if h['houseid'].duplicated().any():
                raise ValueError('Duplicate NHIS household key')
            person['houseid'] = person['SRVY_YR'] + person['HHX']
            person = person.merge(h[['houseid', 'INTV_QRT']], on='houseid', how='left', validate='many_to_one')
            if person['INTV_QRT'].isna().any():
                raise ValueError('NHIS household quarter unmatched')
        else:
            hloc = {}
        person = person[['id', 'PHSTAT', 'INTV_QRT', 'family_respondent_relation']]
        d, _ = merge_one(d, person, f'NHIS {year} person', True)
        m = mortality(path / f'NHIS_{year}_MORT_2019_PUBLIC.dat', True)
        d, unmatched = merge_one(d, m, 'NHIS mortality', False)
        d['stairs'] = nhis_question(d['FLCLIMB'])
        d['health'] = d['PHSTAT'].where(d['PHSTAT'].isin([1, 2, 3, 4, 5]))
        d['hypertension'] = binary_yn(d['HYPEV'])
        d['insulin'] = binary_yn(d['INSLN'])
        d['bmi'] = d['BMI'].where(d['BMI'].gt(0) & d['BMI'].ne(99.99))
        if 'PROX1' not in d:
            d['PROX1'] = np.nan
        d['proxy_raw'] = d['PROXYSA']
        d['proxy2_raw'] = d['PROX1']
        d['admin_eligible'] = ((2019 - d['year']) * 4 + (4 - d['INTV_QRT']) >= 20).astype(int)
        d['design_period'] = np.where(d['year'].le(2005), '2001-2005', '2006-2014')
        d['weight'] = d['weight'] / 14
        dq = 4 * (d['dody'] - d['year']) + d['dodq'] - d['INTV_QRT']
        within = d['status'].eq(1) & dq.between(0, 20)
        event = pd.Series(np.select([within & d['cause'].eq(1), within & d['cause'].notna() & d['cause'].ne(1), within & d['cause'].isna()], [1., 2., 9.], default=0.), index=d.index)
        valid_old = d['outcome_eligible'].astype(bool)
        if not event[valid_old].eq(d.loc[valid_old, 'event5']).all():
            raise ValueError(f'NHIS {year} five-year event disagrees with original reconstruction')
        audits.append({'year': year, 'design_rows': len(d), 'mortality_unmatched': unmatched,
                       'person_matched': len(d), 'adult_matched': len(d),
                       'invalid_quarter': int((~d['INTV_QRT'].isin([1, 2, 3, 4])).sum()),
                       'inadequate_admin_potential': int(d['admin_eligible'].eq(0).sum()),
                       'adult_positions': aloc, 'person_positions': ploc, 'household_positions': hloc,
                       'bmi_topcoded_99_95plus_all_design': int(d['BMI'].eq(99.95).sum())})
        d['survey'] = 'NHIS'
        out.append(d)
    return pd.concat(out, ignore_index=True), audits


def analyse(d: pd.DataFrame, survey: str, audit: list[dict]) -> dict:
    d['age'] = d['age'].clip(upper=80)
    d['y5'] = d['event5'].map({0.: 0., 1.: 1., 2.: 0.})
    old = (d['age'].ge(60) & d['diabetes'].eq(1) & d['walk'].isin([0, 1]) &
           d['model_complete'].astype(bool) & d['outcome_eligible'].astype(bool) &
           d['event5'].isin([0, 1, 2]))
    valid = {'admin': d['admin_eligible'].eq(1), 'stairs': d['stairs'].isin([0, 1]),
             'health': d['health'].isin([1, 2, 3, 4, 5]),
             'hypertension': d['hypertension'].isin([0, 1]),
             'insulin': d['insulin'].isin([0, 1]), 'bmi': d['bmi'].notna()}
    d['old_domain'] = old.astype(int)
    joint = old.copy()
    independent = {}
    sequential = []
    for name, condition in valid.items():
        independent[name] = int((old & ~condition).sum())
        excluded = int((joint & ~condition).sum())
        joint &= condition
        sequential.append({'step': name, 'excluded': excluded, 'remaining': int(joint.sum())})
    d['domain'] = joint.astype(int)
    if not d.loc[joint, 'y5'].isin([0, 1]).all():
        raise ValueError(f'{survey}: invalid final outcome')
    for col in ['age', 'sex', 'smoke', 'disease', 'stroke', 'health', 'hypertension', 'insulin', 'bmi', 'walk', 'stairs', 'weight', 'stratum', 'psu', 'design_period']:
        if d.loc[joint, col].isna().any():
            raise ValueError(f'{survey}: invalid final domain {col}')
    keep = ['id', 'year', 'survey', 'weight', 'stratum', 'psu', 'design_period', 'age', 'sex',
            'smoke', 'disease', 'stroke', 'health', 'hypertension', 'insulin', 'bmi', 'walk',
            'stairs', 'y5', 'event5', 'outcome_eligible', 'admin_eligible', 'old_domain', 'domain', 'proxy_raw']
    if survey == 'NHIS':
        keep += ['proxy2_raw']
    d[keep].to_csv(LOCAL / f'{survey}_design.csv', index=False, encoding='utf-8')
    result = {'survey': survey, 'design_rows': len(d), 'original_domain_n': int(old.sum()),
              'original_heart_death': int((old & d['event5'].eq(1)).sum()),
              'joint_domain_n': int(joint.sum()), 'joint_heart_death': int((joint & d['event5'].eq(1)).sum()),
              'joint_other_death': int((joint & d['event5'].eq(2)).sum()),
              'independent_missing_from_original_domain': independent, 'sequential': sequential}
    (AGG / f'{survey}_flow.json').write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    return result


def main() -> None:
    all_results = []
    for survey, constructor in [('NHANES', construct_nhanes), ('NHIS', construct_nhis)]:
        d = pd.read_csv(TOPIC / 'local_model_inputs' / f'{survey}_local.csv', dtype={'id': 'string'} if survey == 'NHIS' else None)
        if d['id'].duplicated().any():
            raise ValueError(f'{survey} original baseline duplicates')
        d, checks = constructor(d)
        all_results.append(analyse(d, survey, checks))
    receipt = {'files': {s: {'path': str(LOCAL / f'{s}_design.csv'), 'sha256': sha(LOCAL / f'{s}_design.csv')}
                         for s in ['NHIS', 'NHANES']},
               'flow': all_results, 'method_lock': str(STAGE / '00_效应前编码冻结.json'),
               'individual_rows_externalised': False}
    (QA / 'stage1_machine_receipt.json').write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps([{k: x[k] for k in ['survey', 'design_rows', 'original_domain_n', 'original_heart_death', 'joint_domain_n', 'joint_heart_death']} for x in all_results], ensure_ascii=False))


if __name__ == '__main__':
    main()


