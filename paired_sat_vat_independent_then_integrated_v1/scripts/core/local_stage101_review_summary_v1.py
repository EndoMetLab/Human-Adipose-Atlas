"""Summarize GSE184687 dual reference agreement and sample-level marker support."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from local_stage100_reference_dictionary_v1 import read_rows, write_rows


def truth(value):
    return value.upper() == 'TRUE'


def compare_layers(base):
    filename = 'stage101_consensus_nuclei_v1.csv.gz'
    original = {r['cell_id']: r for r in read_rows(base / filename)}
    raw = {r['cell_id']: r for r in read_rows(base / 'raw_umi' / filename)}
    if original.keys() != raw.keys():
        raise ValueError('Query cell sets differ between the two expression layers')
    paired = defaultdict(Counter)
    for cell, before in original.items():
        after = raw[cell]
        if any(before[k] != after[k] for k in ('sample', 'lineage', 'cluster')):
            raise ValueError(f'Query metadata disagrees for {cell}')
        first = before['consensus_state'] if truth(before['pass_060']) else ''
        second = after['consensus_state'] if truth(after['pass_060']) else ''
        if first:
            paired[first, before['sample']]['decontx_n'] += 1
        if second:
            paired[second, before['sample']]['raw_umi_n'] += 1
        if first and first == second:
            paired[first, before['sample']]['same_nuclei_ge060'] += 1
            if truth(before['pass_080']) and truth(after['pass_080']):
                paired[first, before['sample']]['same_nuclei_ge080'] += 1
    name = 'stage101_state_review_summary_v1.csv'
    original_states = {r['state_id']: r for r in read_rows(base / name)}
    states = list(read_rows(base / 'raw_umi' / name))
    assert len(states) == len(original_states) == 18
    sample_ids = sorted(set(r['sample'] for r in raw.values()))
    comparison = []
    for state in states:
        state_id = state['state_id']
        before = original_states[state_id]
        shared_markers = (set(state['display_markers_supported_in_two_samples'].split('|'))
                          & set(before['display_markers_supported_in_two_samples'].split('|'))) - {''}
        shared_samples = [sample for sample in sample_ids if paired[state_id, sample]['same_nuclei_ge060'] >= 3]
        comparison.append({'state_id': state_id, 'state_label': state['state_label'], 'lineage': state['lineage'],
                           'decontx_n_ge060': before['n_dual_agreement_ge060'],
                           'raw_umi_n_ge060': state['n_dual_agreement_ge060'],
                           'decontx_n_ge080': before['n_dual_agreement_ge080'],
                           'raw_umi_n_ge080': state['n_dual_agreement_ge080'],
                           'same_nuclei_ge060': sum(paired[state_id, s]['same_nuclei_ge060'] for s in sample_ids),
                           'same_nuclei_ge080': sum(paired[state_id, s]['same_nuclei_ge080'] for s in sample_ids),
                           'shared_samples_with_3_nuclei_ge060': '|'.join(shared_samples),
                           'shared_display_markers_supported': '|'.join(sorted(shared_markers)),
                           'both_layers_multisample_marker_support': truth(state['candidate_with_multisample_marker_support'])
                           and truth(before['candidate_with_multisample_marker_support']),
                           'same_nuclei_and_marker_support': len(shared_samples) >= 3 and len(shared_markers) >= 2})
    write_rows(base / 'stage101_count_layer_concordance_v1.csv', comparison[0].keys(), comparison)


def main(root, layer):
    output = root / 'analysis/77_stage101_neck_sat_mapping_v1'
    if layer == 'raw_umi':
        output /= 'raw_umi'
    reference = root / 'analysis/76_stage100_adipose_reference_v1'
    states = [r for r in read_rows(reference / 'stage100_state_dictionary_v1.csv')
              if r['core_transfer_class'] == 'TRUE']
    priority = {r['state_id']: float(r['minimum_stage100_f1'])
                for r in read_rows(output / 'stage101_stage100_priority_states_v1.csv')}
    by_sample = defaultdict(Counter)
    strong_by_sample = defaultdict(Counter)
    for row in read_rows(output / 'stage101_state_by_sample_cluster_v1.csv'):
        state, sample = row['consensus_state'], row['sample']
        by_sample[state][sample] += int(row['pass_060'])
        strong_by_sample[state][sample] += int(row['pass_080'])
    support = defaultdict(lambda: defaultdict(set))
    for row in read_rows(output / 'stage101_consensus_marker_support_v1.csv'):
        if (float(row['pct_target']) - float(row['pct_other']) >= .05 and
                float(row['mean_log1p_cp10k_target']) > float(row['mean_log1p_cp10k_other'])):
            support[row['state_id']][row['query_gene']].add(row['sample'])
    rows = []
    for state in states:
        state_id = state['state_id']
        markers = sorted(gene for gene, samples in support[state_id].items() if len(samples) >= 2)
        display = set(state['display_markers'].replace('_', '-').split('|'))
        display_support = sorted(display.intersection(markers))
        samples = sorted(sample for sample, count in by_sample[state_id].items() if count >= 3)
        rows.append({'state_id': state_id, 'state_label': state['unified_state'], 'lineage': state['lineage'],
                     'priority_min_stage100_f1': priority.get(state_id),
                     'n_dual_agreement_ge060': by_sample[state_id].total(),
                     'n_dual_agreement_ge080': strong_by_sample[state_id].total(),
                     'samples_with_3_nuclei_ge060': '|'.join(samples),
                     'n_samples_with_3_nuclei_ge060': len(samples),
                     'display_markers_supported_in_two_samples': '|'.join(display_support),
                     'all_panel_markers_supported_in_two_samples': '|'.join(markers),
                     'candidate_with_multisample_marker_support': len(samples) >= 3 and len(display_support) >= 2})
    write_rows(output / 'stage101_state_review_summary_v1.csv', rows[0].keys(), rows)
    if layer == 'raw_umi':
        compare_layers(output.parent)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--layer', choices=('decontx', 'raw_umi'), default='decontx')
    main(Path(__file__).resolve().parents[2], parser.parse_args().layer)
