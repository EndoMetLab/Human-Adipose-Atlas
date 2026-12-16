"""Compare scANVI and scPoli on the frozen Stage 100 folds."""

import argparse
import os
import random
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch
from scipy.io import mmread


SEED = 10097
UNKNOWN = 'unknown'
MODELS = ('scANVI', 'scPoli')
OUT_COLUMNS = ['cell_key', 'dataset', 'donor_id', 'depot', 'state_id', 'core_transfer_class',
               'independent_state', 'lineage', 'role']


def scanvi(data):
    from scvi import model, settings

    settings.seed = SEED
    reference = data[data.obs['role'] == 'fit'].copy()
    model.SCVI.setup_anndata(reference, batch_key='batch', labels_key='label')
    base = model.SCVI(reference, n_hidden=96, n_latent=15, n_layers=2,
                     use_layer_norm='both', use_batch_norm='none', encode_covariates=True)
    train_opts = dict(accelerator='cpu', devices=1, batch_size=512, enable_progress_bar=False,
                      enable_model_summary=False, logger=False, early_stopping=False)
    base.train(max_epochs=25, **train_opts)
    fitted = model.SCANVI.from_scvi_model(base, unlabeled_category=UNKNOWN, labels_key='label')
    fitted.train(max_epochs=15, **train_opts)
    for role in ('calibration', 'test'):
        query = data[data.obs['role'] == role].copy()
        adapted = model.SCANVI.load_query_data(query, fitted, accelerator='cpu', device=1)
        adapted.train(max_epochs=12, plan_kwargs={'weight_decay': 0.0}, **train_opts)
        scores = adapted.predict(soft=True)
        yield role, scores.idxmax(axis=1).to_numpy(), scores.max(axis=1).to_numpy()


def scpoli(data):
    import scanpy as sc
    from scarches.models.scpoli import scPoli

    # Use log-normalized counts with the MSE reconstruction loss.
    data = data.copy()
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    # The scArches 0.6.1 prototype initializer expects a dense two-dimensional array.
    data.X = data.X.toarray()
    reference = data[data.obs['role'] == 'fit'].copy()
    fitted = scPoli(reference, condition_keys='batch', cell_type_keys='label',
                    unknown_ct_names=[UNKNOWN], recon_loss='mse', hidden_layer_sizes=[96, 64],
                    latent_dim=15, embedding_dims=5)
    fitted.train(n_epochs=35, pretraining_epochs=27, eta=10, batch_size=512,
                 unlabeled_prototype_training=False)
    for role in ('calibration', 'test'):
        query = data[data.obs['role'] == role].copy()
        adapted = scPoli.load_query_data(query, fitted, labeled_indices=[], unknown_ct_names=[UNKNOWN])
        adapted.train(n_epochs=15, pretraining_epochs=15, eta=10, batch_size=512,
                      unlabeled_prototype_training=False)
        result = adapted.classify(query, scale_uncertainties=False)['label']
        distance = np.asarray(result['uncert'])
        yield role, np.asarray(result['preds']), 1 / (1 + np.maximum(0, distance))


def run(scratch, output, model_name, fold):
    target = output / f'stage100_{model_name}_{fold}_predictions.csv.gz'
    protocol = {'scANVI': 'count_nb_v1', 'scPoli': 'dense_mse_v1'}[model_name]
    if target.exists() and (model_name == 'scANVI' or
            pd.read_csv(target, nrows=1).iloc[0].get('model_protocol') == protocol):
        print(f'Reusing completed {model_name} {fold}', flush=True)
        return
    print(f'Running {model_name} {fold}', flush=True)
    if not (output / f'stage100_{fold}_split.csv').exists():
        raise FileNotFoundError(f'Anchor fold manifest is missing for {fold}')
    work = scratch / fold
    metadata = pd.read_csv(work / 'metadata.csv', dtype={'donor_id': str})
    counts = mmread(work / 'counts.mtx').T.tocsr().astype(np.float32)
    genes = (work / 'genes.txt').read_text(encoding='utf-8').splitlines()
    # Query labels are available only to the evaluation export.
    model_obs = pd.DataFrame(index=metadata['cell_key'])
    model_obs['role'] = metadata['role'].to_numpy()
    model_obs['batch'] = (metadata['dataset'] + '__' + metadata['donor_id']).to_numpy()
    model_obs['label'] = np.where(metadata['role'] == 'fit', metadata['state_id'], UNKNOWN)
    assert model_obs.index.is_unique and counts.shape == (len(model_obs), len(genes))
    data = ad.AnnData(counts, obs=model_obs, var=pd.DataFrame(index=genes))
    random.seed(SEED)
    np.random.seed(SEED)
    torch.manual_seed(SEED)
    prediction = scanvi if model_name == 'scANVI' else scpoli
    tables = []
    expected = set(model_obs.loc[model_obs['role'] == 'fit', 'label'])
    for role, labels, confidence in prediction(data):
        frame = metadata.loc[metadata['role'] == role, OUT_COLUMNS].copy()
        assert set(labels) <= expected and np.isfinite(confidence).all()
        frame['predicted.id'] = labels
        frame['prediction.score.max'] = confidence
        frame['model_protocol'] = protocol
        tables.append(frame)
    temporary = target.with_suffix('.tmp')
    pd.concat(tables, ignore_index=True).to_csv(temporary, index=False, compression='gzip')
    os.replace(temporary, target)
    print(f'Completed {model_name} {fold}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--model', choices=MODELS, required=True)
    parser.add_argument('--fold', required=True)
    args = parser.parse_args()
    torch.set_num_threads(4)
    try:
        run(args.scratch, args.out, args.model, args.fold)
    except Exception:
        traceback.print_exc()
        raise SystemExit(1)
