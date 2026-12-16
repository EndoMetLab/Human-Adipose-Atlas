"""Validate the fixed ADP.006 expression program at the donor/sample level."""

import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path

from anndata.io import read_elem
import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats


GENES = ('NRCAM', 'TBX15', 'GRIA4', 'ABLIM3')
LEGACY = ('NRCAM', 'GRIA4', 'ABLIM3')
PRIMARY_LABELS = ('Adipo1', 'Adipo2')
ALL_LABELS = (*PRIMARY_LABELS, 'Adipo3')
DEPTH = 1_000
DRAWS = 32
SEED = 10906
MIN_NUCLEI = 20
COLLECTION = '6b701826-37bb-4356-9792-ff41fc4c3161'
DATASET = '9d8e5dca-03a3-457d-b7fb-844c75735c83'
VERSION = 'a2f61ea6-e115-4304-a674-0ce025e98788'
GROUP = ['donor_id', 'sample_id', 'depot', 'origin', 'paired']
METRICS = ['ADP006_4gene', 'ADP006_depth1000', 'ADP006_4gene_pseudobulk',
           'NRCAM_TBX15', 'GRIA4_NRCAM_ABLIM3', *GENES, *[f'{g}_detected' for g in GENES]]


def sha256(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def depth_score(counts, library_size, rng):
    valid = library_size >= DEPTH
    result = np.full(len(counts), np.nan)
    if not valid.any():
        return result
    score = np.zeros(valid.sum())
    for _ in range(DRAWS):
        lib = library_size[valid].copy()
        draw = np.full(valid.sum(), DEPTH, dtype=np.int64)
        for x in counts[valid].T:
            y = rng.hypergeometric(x, lib - x, draw)
            score += np.log1p(y * (1e4 / DEPTH))
            lib -= x
            draw -= y
    result[valid] = score / (DRAWS * len(GENES))
    return result


def read_counts(source):
    rng = np.random.default_rng(SEED)
    frames = []
    with h5py.File(source, 'r') as h:
        obs, var = read_elem(h['obs']), read_elem(h['raw/var'])
        assert len(obs) == 65668 and obs.index.is_unique and var.index.is_unique
        raw = h['raw/X']
        assert raw.attrs['encoding-type'] == 'csr_matrix'
        assert tuple(raw.attrs['shape']) == (len(obs), len(var))
        symbols = var['feature_name'].astype(str) if 'feature_name' in var else var.index.astype(str)
        ids = [np.flatnonzero(np.asarray(symbols) == gene) for gene in GENES]
        if any(len(x) != 1 for x in ids):
            raise ValueError(f'Program genes must map one-to-one. Found {dict(zip(GENES, map(len, ids)))}')
        idx = np.array([x.item() for x in ids])
        gene_ids = dict(zip(GENES, var.index[idx].astype(str)))
        obs['depot'] = obs.tissue.astype(str).map({'subcutaneous abdominal adipose tissue': 'SAT',
                                                 'visceral abdominal adipose tissue': 'IAT'})
        assert obs[['donor_id', 'sample_id', 'origin', 'depot', 'author_cell_type']].notna().all().all()
        samples = obs[['donor_id', 'sample_id', 'depot', 'origin', 'BMI', 'HbA1c', 'sex']].drop_duplicates()
        assert len(samples) == 22 and samples.sample_id.is_unique and samples.donor_id.nunique() == 19
        assert not samples.duplicated(['donor_id', 'depot']).any()
        paired_donors = samples['donor_id'].value_counts().loc[lambda n: n == 2].index
        assert len(paired_donors) == 3 and set(samples[samples.origin.eq('SQ')].depot) == {'SAT'}
        assert set(samples[samples.depot.eq('IAT')].origin) == {'GC', 'OM'}
        obs['paired'] = obs.donor_id.isin(paired_donors)
        samples['paired'] = samples.donor_id.isin(paired_donors)
        keep = obs.author_cell_type.isin(ALL_LABELS).to_numpy()
        ptr = raw['indptr'][:].astype(np.int64)
        assert ptr[-1] == len(raw['data']) == len(raw['indices'])
        entries_checked = 0
        for start in range(0, len(obs), 512):
            stop = min(start + 512, len(obs))
            a, b = ptr[start], ptr[stop]
            vals = raw['data'][a:b]
            assert (np.isfinite(vals) & (vals >= 0) & (vals == np.rint(vals))).all(), (start, stop)
            entries_checked += b - a
            take = np.flatnonzero(keep[start:stop])
            if not len(take):
                continue
            assert (vals <= np.iinfo(np.int32).max).all()
            x = sparse.csr_matrix((vals.astype(np.int32), raw['indices'][a:b], ptr[start:stop + 1] - a),
                                  shape=(stop - start, len(var)))[take]
            x.sum_duplicates()
            x.eliminate_zeros()
            lib = np.asarray(x.sum(axis=1)).ravel().astype(np.int64)
            assert (lib > 0).all()
            counts = x[:, idx].toarray().astype(np.int64)
            expressions = np.log1p(counts * (1e4 / lib[:, None]))
            selected = obs.iloc[start + take][GROUP + ['author_cell_type']].copy()
            selected['n_umi'] = lib
            selected['n_features'] = x.getnnz(axis=1)
            selected['ADP006_4gene'] = expressions.mean(axis=1)
            selected['ADP006_depth1000'] = depth_score(counts, lib, rng)
            selected['NRCAM_TBX15'] = expressions[:, :2].mean(axis=1)
            selected['GRIA4_NRCAM_ABLIM3'] = expressions[:, [GENES.index(g) for g in LEGACY]].mean(axis=1)
            for j, g in enumerate(GENES):
                selected[g] = expressions[:, j]
                selected[f'{g}_detected'] = counts[:, j] > 0
                selected[f'{g}_count'] = counts[:, j]
            frames.append(selected)
        assert entries_checked == ptr[-1]
    cells = pd.concat(frames, verify_integrity=True)
    assert len(cells) == int(keep.sum())
    return samples, cells, {'nuclei': len(obs), 'features': len(var), 'count_entries_checked': int(entries_checked),
                            'gene_ids': gene_ids, 'paired_donors': sorted(paired_donors.astype(str))}


def aggregate(cells):
    qc = cells.n_umi.ge(500) & cells.n_features.ge(200)
    primary = cells.author_cell_type.isin(PRIMARY_LABELS)
    frames = []
    for schema, mask in [('primary', qc & primary), ('author_qc_only', primary), ('including_Adipo3', qc)]:
        g = cells.loc[mask].groupby(GROUP, observed=True)
        x = g[[m for m in METRICS if m != 'ADP006_4gene_pseudobulk']].mean()
        x['ADP006_4gene_pseudobulk'] = np.log1p(g[[f'{k}_count' for k in GENES]].sum().div(g.n_umi.sum(), axis=0) * 1e4).mean(axis=1)
        x['n_nuclei'] = g.size()
        x['n_depth1000'] = g.ADP006_depth1000.count()
        x['median_umi'] = g.n_umi.median()
        x['median_features'] = g.n_features.median()
        x['set'] = schema
        frames.append(x.reset_index())
    return pd.concat(frames, ignore_index=True)


def contrasts(table):
    records, pair_rows = [], []
    rng = np.random.default_rng(SEED)
    for schema, d in table.groupby('set'):
        for measure in METRICS:
            ncol = 'n_depth1000' if measure == 'ADP006_depth1000' else 'n_nuclei'
            x = d.loc[d[ncol].ge(MIN_NUCLEI)].dropna(subset=[measure])
            pairs = (x[x.paired].pivot(index='donor_id', columns='depot', values=measure)
                     .reindex(columns=['SAT', 'IAT']).dropna())
            delta = (pairs.SAT - pairs.IAT).to_numpy()
            for donor, row in pairs.iterrows():
                pair_rows.append({'set': schema, 'metric': measure, 'donor_id': donor,
                                  'SAT': row.SAT, 'IAT': row.IAT, 'SAT_minus_IAT': row.SAT - row.IAT})
            if len(delta):
                signs = np.array(np.meshgrid(*([[-1, 1]] * len(delta)))).reshape(len(delta), -1).T
                p = np.mean(np.abs(signs @ delta) >= abs(delta.sum()) - 1e-12)
                records.append({'set': schema, 'metric': measure, 'analysis': 'paired',
                                'n_SAT': len(pairs), 'n_IAT': len(pairs), 'SAT_mean': pairs.SAT.mean(),
                                'IAT_mean': pairs.IAT.mean(), 'SAT_minus_IAT_mean': delta.mean(),
                                'n_SAT_higher': int((delta > 1e-12).sum()), 'p_nominal': p})
            for name, mask in [('unpaired_only', ~x.paired), ('unpaired_GC_only', ~x.paired & x.origin.isin(['SQ', 'GC']))]:
                a = x.loc[mask & x.depot.eq('SAT'), measure].to_numpy()
                b = x.loc[mask & x.depot.eq('IAT'), measure].to_numpy()
                if min(len(a), len(b)) < 2:
                    continue
                perm = stats.permutation_test((a, b), lambda u, v, axis: u.mean(axis=axis) - v.mean(axis=axis),
                                              n_resamples=np.inf, vectorized=True, batch=1024, alternative='two-sided')
                boot = (rng.choice(a, (10000, len(a))).mean(axis=1) - rng.choice(b, (10000, len(b))).mean(axis=1))
                ci = np.quantile(boot, [.025, .975])
                records.append({'set': schema, 'metric': measure, 'analysis': name, 'n_SAT': len(a), 'n_IAT': len(b),
                                'SAT_mean': a.mean(), 'IAT_mean': b.mean(), 'SAT_minus_IAT_mean': a.mean() - b.mean(),
                                'ci_low_percentile_bootstrap': ci[0], 'ci_high_percentile_bootstrap': ci[1],
                                'p_nominal': perm.pvalue})
    return pd.DataFrame(records), pd.DataFrame(pair_rows)


def main(source, out):
    out.mkdir(parents=True, exist_ok=True)
    samples, cells, input_audit = read_counts(source)
    score = aggregate(cells)
    result, pairs = contrasts(score)
    primary = score[score['set'].eq('primary')]
    assert len(primary) == 22 and len(pairs.query("`set` == 'primary' and metric == 'ADP006_4gene'")) == 3
    assert pd.merge(samples, primary, on=GROUP, validate='one_to_one').shape[0] == 22
    samples = samples.assign(author_mature_nuclei=samples.sample_id.map(cells.loc[cells.author_cell_type.isin(PRIMARY_LABELS)].sample_id.value_counts()))
    samples.to_csv(out / 'sample_inventory.csv', index=False)
    score.to_csv(out / 'sample_program_scores.csv', index=False)
    result.to_csv(out / 'donor_level_contrasts.csv', index=False)
    pairs.to_csv(out / 'paired_donor_deltas.csv', index=False)
    audit = {'collection_id': COLLECTION, 'dataset_id': DATASET, 'dataset_version_id': VERSION,
             'paper_doi': '10.1038/s41467-026-75426-6',
             'source': source.name, 'source_url': f'https://datasets.cellxgene.cziscience.com/{VERSION}.h5ad',
             'source_bytes': source.stat().st_size, 'sha256': sha256(source), 'expression_layer': 'raw/X',
             **input_audit, 'primary_program': GENES, 'primary_author_labels': PRIMARY_LABELS,
             'primary_program_unit': 'mean of four per-nucleus log1p(CP10K) values, averaged within each sample',
             'primary_qc': {'min_umi': 500, 'min_features': 200, 'min_nuclei_per_sample': MIN_NUCLEI},
             'depth_sensitivity': {'target_umi': DEPTH, 'replicates': DRAWS, 'seed': SEED},
             'samples': len(samples), 'donors': samples.donor_id.nunique(),
             'primary_nuclei': int(primary.n_nuclei.sum()), 'primary_nuclei_by_depot': primary.groupby('depot').n_nuclei.sum().to_dict(),
             'package_versions': {lib: version(lib) for lib in ('anndata', 'h5py', 'numpy', 'pandas', 'scipy')},
             'script_sha256': sha256(Path(__file__))}
    (out / 'run_audit.json').write_text(json.dumps(audit, indent=2) + '\n', encoding='utf-8')
    print(result[(result['set'] == 'primary') & result.metric.str.startswith('ADP006')].to_string(index=False), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    main(args.source, args.out)
