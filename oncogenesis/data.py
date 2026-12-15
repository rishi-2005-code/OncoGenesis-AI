"""GDSC2 response and independently sourced molecular feature ingestion."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd


def sha256(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read_gdsc(path):
    path = Path(path)
    raw = pd.read_excel(path) if path.suffix.lower() == '.xlsx' else pd.read_csv(path)
    required = ['COSMIC_ID', 'DRUG_ID', 'TCGA_DESC', 'LN_IC50']
    if 'TCGA_DESC' not in raw and 'CANCER_TYPE' in raw:
        raw = raw.rename(columns={'CANCER_TYPE': 'TCGA_DESC'})
    if not set(required).issubset(raw.columns):
        raise ValueError(f'Missing GDSC columns: {set(required)-set(raw.columns)}')
    raw = raw.loc[raw.TCGA_DESC.astype(str).str.strip().str.upper().isin(['BRCA', 'BREAST', 'BREAST CANCER', 'BREAST INVASIVE CARCINOMA']), required].copy()
    raw = raw.dropna(subset=['COSMIC_ID', 'DRUG_ID'])
    raw['LN_IC50'] = pd.to_numeric(raw.LN_IC50, errors='coerce')
    raw = raw.loc[np.isfinite(raw.LN_IC50)].rename(columns={'COSMIC_ID':'cell_id','DRUG_ID':'drug_id','LN_IC50':'response'})
    for col in ['cell_id','drug_id']:
        raw[col] = raw[col].astype(str).str.replace(r'\.0$', '', regex=True).str.strip()
    return raw.groupby(['cell_id','drug_id'], as_index=False).response.median()


def read_features(path):
    df = pd.read_csv(path, dtype={'cell_id':str})
    if 'cell_id' not in df or len(df.columns)<2:
        raise ValueError('Feature CSV requires cell_id and at least one numeric feature')
    df['cell_id'] = df.cell_id.str.strip().str.replace(r'\.0$', '', regex=True)
    if df.cell_id.isna().any() or df.cell_id.duplicated().any() or df.cell_id.eq('').any():
        raise ValueError('Missing or duplicated feature cell IDs')
    df = df.set_index('cell_id').apply(pd.to_numeric, errors='raise').replace([np.inf,-np.inf], np.nan)
    if not all(str(c).startswith('gene_') for c in df.columns):
        raise ValueError('Use gene_ prefix for independently measured molecular features; no response-derived features')
    return df


def synthetic(seed=42):
    rng = np.random.default_rng(seed)
    ids = [f'SYN{i:03}' for i in range(60)]
    x = rng.normal(size=(60, 12))
    features = pd.DataFrame(x, index=ids, columns=[f'gene_{i}' for i in range(12)])
    rows = []
    for j in range(8):
        weights = rng.normal(size=12) / 2
        y = x @ weights + j/2 + rng.normal(0, .5, 60)
        rows.extend((cell, f'DEMO{j}', float(v)) for cell,v in zip(ids,y))
    return pd.DataFrame(rows, columns=['cell_id','drug_id','response']), features
