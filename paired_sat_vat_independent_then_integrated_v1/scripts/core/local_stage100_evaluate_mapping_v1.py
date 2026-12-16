"""Evaluate frozen cross-cohort predictions with train-cohort calibration only."""

import argparse
from collections import Counter
from itertools import groupby
from pathlib import Path
from statistics import mean

from local_stage100_reference_dictionary_v1 import read_rows, write_rows


UNKNOWN = 'outside_core'
MIN_CALIBRATION_PRECISION = 0.85
MIN_CALIBRATION_ACCEPTED = 50


def fraction(a, b):
    return a / b if b else None


def metrics(rows, classes, threshold):
    observed, predicted, correct = Counter(), Counter(), Counter()
    confusion = Counter()
    for row in rows:
        truth = row['truth']
        guess = row['predicted.id'] if row['score'] >= threshold else 'rejected'
        observed[truth] += 1
        predicted[guess] += 1
        confusion[truth, guess] += 1
        if truth == guess:
            correct[truth] += 1
    per_state = []
    for state_id in classes:
        recall = fraction(correct[state_id], observed[state_id])
        precision = fraction(correct[state_id], predicted[state_id])
        if observed[state_id]:
            f1 = 2 * correct[state_id] / (observed[state_id] + predicted[state_id])
        else:
            f1 = None
        per_state.append({'state_id': state_id, 'true_n': observed[state_id], 'predicted_n': predicted[state_id],
                          'correct_n': correct[state_id], 'recall': recall, 'precision': precision, 'f1': f1})
    accepted = len(rows) - predicted['rejected']
    outside = observed[UNKNOWN]
    known = len(rows) - outside
    macro_f1 = [x['f1'] for x in per_state if x['f1'] is not None]
    summary = {'query_n': len(rows), 'core_n': known, 'outside_core_n': outside,
               'accepted_n': accepted, 'coverage': fraction(accepted, len(rows)),
               'core_accuracy_with_rejections_counted_as_misses': fraction(sum(correct.values()), known),
               'precision_all_accepted': fraction(sum(correct.values()), accepted),
               'outside_core_rejection_rate': fraction(confusion[UNKNOWN, 'rejected'], outside),
               'macro_f1_core': mean(macro_f1) if macro_f1 else None}
    return summary, per_state, confusion


def calibrate(rows):
    eligible = []
    accepted = correct = 0
    for threshold, tied in groupby(sorted(rows, key=lambda row: -row['score']), key=lambda row: row['score']):
        for row in tied:
            accepted += 1
            correct += row['predicted.id'] == row['truth']
        precision = correct / accepted
        if accepted >= MIN_CALIBRATION_ACCEPTED and precision >= MIN_CALIBRATION_PRECISION:
            eligible.append((accepted, precision, threshold))
    if not eligible:
        return {'calibration_status': 'target_not_met_reject_all', 'threshold': 1.01,
                'n_calibration_accepted': 0, 'calibration_precision': None}
    n, precision, threshold = max(eligible, key=lambda x: (x[0], x[1], -x[2]))
    return {'calibration_status': 'target_met', 'threshold': threshold,
            'n_calibration_accepted': n, 'calibration_precision': precision}


def main(output):
    states = {x['state_id']: x for x in read_rows(output / 'stage100_state_dictionary_v1.csv')}
    summaries, by_state, confusions, by_donor = [], [], [], []
    fold_queries = {}
    for path in sorted(output.glob('stage100_*_predictions.csv.gz')):
        model, remainder = path.name.removeprefix('stage100_').removesuffix('_predictions.csv.gz').split('_', 1)
        source, lineage = remainder.split('__', 1)
        classes = [s for s, info in states.items() if info['lineage'] == lineage and info['core_transfer_class'] == 'TRUE']
        rows = list(read_rows(path))
        assert len(rows) == len({x['cell_key'] for x in rows})
        for row in rows:
            row['truth'] = row['state_id'] if row['core_transfer_class'].upper() == 'TRUE' else UNKNOWN
            row['score'] = float(row['prediction.score.max'])
            assert row['predicted.id'] in classes and 0 <= row['score'] <= 1.000001
            row['score'] = min(1.0, row['score'])
        cal = [x for x in rows if x['role'] == 'calibration']
        test = [x for x in rows if x['role'] == 'test']
        assert cal and test and {x['dataset'] for x in cal} == {source}
        targets = {x['dataset'] for x in test}
        assert len(targets) == 1 and source not in targets
        split = list(read_rows(output / f'stage100_{source}__{lineage}_split.csv'))
        fit_donors = {x['donor_id'] for x in split if x['role'] == 'fit'}
        assert not (fit_donors & {x['donor_id'] for x in cal})
        assert set(classes) == {x['state_id'] for x in split if x['role'] == 'fit'}
        assert Counter((x['role'], x['dataset'], x['donor_id'], x['state_id']) for x in rows) == {
            (x['role'], x['dataset'], x['donor_id'], x['state_id']): int(x['N'])
            for x in split if x['role'] != 'fit'}
        identities = {(x['cell_key'], x['role'], x['state_id'], x['independent_state']) for x in rows}
        assert fold_queries.setdefault((source, lineage), identities) == identities
        details = calibrate(cal)
        for setting, cutoff in [('forced_label', 0), ('calibrated_rejection', details['threshold'])]:
            prefix = {'model': model, 'train_cohort': source, 'test_cohort': next(iter(targets)),
                      'lineage': lineage, 'mode': setting}
            agg, per_state, confusion = metrics(test, classes, cutoff)
            summaries.append({**prefix, 'score_cutoff': cutoff, 'calibration_n': len(cal), **details, **agg})
            by_state.extend({**prefix, 'state_label': states[x['state_id']]['unified_state'], **x} for x in per_state)
            confusions.extend({**prefix, 'true_label': t, 'predicted_label': p, 'n': n}
                              for (t, p), n in sorted(confusion.items()))
            for donor in sorted({x['donor_id'] for x in test}):
                donor_test = [x for x in test if x['donor_id'] == donor]
                for depot in ('both', 'SAT', 'VAT'):
                    subset = donor_test if depot == 'both' else [x for x in donor_test if x['depot'] == depot]
                    if subset:
                        donor_summary, _, _ = metrics(subset, classes, cutoff)
                        by_donor.append({**prefix, 'donor_id': donor, 'depot': depot, **donor_summary})
    if not summaries:
        raise ValueError('No prediction files to evaluate')
    for name, table in [('summary', summaries), ('per_state', by_state), ('confusion', confusions), ('per_donor', by_donor)]:
        write_rows(output / f'stage100_transfer_{name}_v1.csv', table[0].keys(), table)
    print(f'Evaluated {len(summaries) // 2} model/cohort/lineage combinations.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parents[2] / 'analysis/76_stage100_adipose_reference_v1')
    main(parser.parse_args().out)
