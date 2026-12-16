"""Build the Stage 97.1 annotation release from the frozen Stage 86/88/90/97.1 records."""

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median


LINEAGES = {'Adipocyte': ('Adipocyte', 'ADP'), 'Stromal_ASC': ('Stromal/ASC', 'ASC'),
            'Myeloid_DC': ('Myeloid/DC', 'MYE')}
LEVEL1 = dict(zip(('Adipocyte', 'Stromal/ASC', 'Myeloid/DC', 'Endothelial',
                   'Lymphatic endothelial', 'Mesothelial', 'Mesothelial/stromal',
                   'Pericyte/SMC', 'Lymphoid', 'Mast', 'Neural-like'),
                  ('ADP', 'ASC', 'MYE', 'END', 'LYE', 'MES', 'MSI', 'PSC', 'LYM', 'MAS', 'NEU')))
COHORTS = ('CAP', 'GSE176171')
CORE = 'locked_cross_cohort'


def read_rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as handle:
        yield from csv.DictReader(handle)


def write_rows(path, fields, rows):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'wt', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main(root):
    analysis = root / 'analysis'
    output = analysis / '76_stage100_adipose_reference_v1'
    output.mkdir(exist_ok=True)
    decisions_file = (analysis / '73_stage97_1_final_postintegration_annotation_v1'
                      / 'stage97_1_all_lineages_final_annotation_decision_table_v1.csv')
    crosswalk_file = (analysis / '68_final_lineage_harmony_integration_v1'
                      / 'stage90_unified_state_mapping_v1.csv')
    atlas_file = (analysis / '65_clean_all_cell_atlas_manifest_v1'
                  / 'stage86_clean_all_cell_manifest_v1.csv.gz')
    pair_file = (analysis / '19_two_cohort_paired_broad_composition_v1' / 'source_data'
                 / 'stage39_two_cohort_pair_id_original_donor_crosswalk_v1.csv')
    inputs = [decisions_file, crosswalk_file, atlas_file, pair_file]
    pairs = defaultdict(set)
    for row in read_rows(pair_file):
        pairs[row['cohort']].add(row['original_donor_id'])
    assert {k: len(v) for k, v in pairs.items()} == {'CAP': 7, 'GSE176171': 10}
    state_map = {}
    aliases = defaultdict(set)
    for row in read_rows(crosswalk_file):
        key = row['lineage'], row['dataset'], row['independent_state']
        if key in state_map:
            raise ValueError(f'Duplicate independent state mapping: {key}')
        state_map[key] = row['unified_state']
        aliases[row['lineage'], row['unified_state'], row['dataset']].add(row['independent_state'])
    decisions = list(read_rows(decisions_file))
    assert Counter(x['lineage'] for x in decisions if x['final_annotation_tier'] == CORE) == {
        'Adipocyte': 4, 'Stromal_ASC': 7, 'Myeloid_DC': 7}
    assert len(decisions) == len({(r['lineage'], r['unified_state']) for r in decisions}) == 39
    assigned_ids = {}
    for lineage, (_, code) in LINEAGES.items():
        states = sorted(r['unified_state'] for r in decisions if r['lineage'] == lineage)
        assigned_ids.update({(lineage, s): f'{code}.{i:03d}' for i, s in enumerate(states, 1)})
    previous_file = output / 'stage100_state_dictionary_v1.csv'
    if previous_file.exists():
        previous = {(r['lineage'], r['unified_state']): r['state_id'] for r in read_rows(previous_file)}
        if previous != assigned_ids:
            raise ValueError('The v1 state IDs are frozen. Use a new release for ontology changes.')

    cells = {}
    state_counts = Counter()
    lineage_counts = Counter()
    cohort_support = Counter()
    marker_panel = {}
    marker_candidates = {}
    for lineage in LINEAGES:
        folder = analysis / '66_final_lineage_integration_manifests_v1'
        manifest = folder / f'stage88_{lineage}_final_integration_manifest_v1.csv.gz'
        folder = analysis / '72_stage97_postintegration_state_marker_validation_v1' / lineage
        candidates = folder / 'stage97_cross_cohort_state_marker_top_candidates_v1.csv'
        panel = decisions_file.parent / f'stage97_1_{lineage}_marker_dotplot_source_v1.csv'
        inputs.extend([manifest, candidates, panel])
        for row in read_rows(manifest):
            dataset = row['dataset']
            state = state_map[lineage, dataset, row['independent_state']]
            state_id = assigned_ids[lineage, state]
            cell_key = row['cell_key']
            if cell_key in cells:
                raise ValueError(f'Duplicate lineage cell key: {cell_key}')
            cells[cell_key] = (lineage, state_id, row['independent_state'], row['library_id'],
                               row['donor_id'], row['depot'])
            cohort_support[dataset, state_id] += 1
            if row['donor_id'] in pairs[dataset] and row['depot'] in ('SAT', 'VAT'):
                group = dataset, row['donor_id'], row['depot']
                state_counts[(*group, state_id)] += 1
                lineage_counts[(*group, lineage)] += 1
        for row in read_rows(panel):
            key = lineage, row['unified_state']
            marker_panel.setdefault(key, {})[row['gene']] = int(row['marker_order'])
        for row in read_rows(candidates):
            if row['evidence_class'] == 'replicated_strict':
                marker_candidates.setdefault((lineage, row['unified_state']), []).append(row['gene'])

    dictionary = []
    paired_effects = []
    by_id = {}
    for row in decisions:
        lineage, state = key = row['lineage'], row['unified_state']
        state_id = assigned_ids[key]
        tier = row['final_annotation_tier']
        rec = {'state_id': state_id, 'level1_id': LEVEL1[LINEAGES[lineage][0]], **row,
               'core_transfer_class': 'TRUE' if tier == CORE else 'FALSE',
               'display_markers': '|'.join(sorted(marker_panel[key], key=marker_panel[key].get)),
               'strict_replicated_marker_examples': '|'.join(marker_candidates.get(key, [])[:8]),
               'external_validation_on_v1': 'pending'}
        for dataset in COHORTS:
            assert cohort_support[dataset, state_id] == int(row[f'{dataset}_cells'] or 0)
            rec[f'{dataset}_independent_labels'] = '|'.join(sorted(aliases[lineage, state, dataset]))
            deltas = []
            for donor in sorted(pairs[dataset]):
                sat_total = lineage_counts[dataset, donor, 'SAT', lineage]
                vat_total = lineage_counts[dataset, donor, 'VAT', lineage]
                if not (sat_total and vat_total and cohort_support[dataset, state_id]):
                    continue
                sat = state_counts[dataset, donor, 'SAT', state_id] / sat_total
                vat = state_counts[dataset, donor, 'VAT', state_id] / vat_total
                deltas.append(vat - sat)
                paired_effects.append({'state_id': state_id, 'cohort': dataset, 'donor_id': donor,
                                       'SAT_fraction': sat, 'VAT_fraction': vat,
                                       'VAT_minus_SAT_fraction': vat - sat})
            rec[f'{dataset}_depot_pairs'] = len(deltas)
            rec[f'{dataset}_median_VAT_minus_SAT_fraction'] = median(deltas) if deltas else ''
        dictionary.append(rec)
        by_id[state_id] = rec

    broad_support = Counter()
    seen = set()
    fine_seen = set()
    counts = Counter()

    def atlas_rows():
        for row in read_rows(atlas_file):
            cell_key, level1 = row['cell_key'], row['broad_cell_type']
            if cell_key in seen or row['keep_for_clean_atlas'] != 'TRUE':
                raise ValueError(f'Unexpected Stage 86 cell: {cell_key}')
            seen.add(cell_key)
            dataset = row['dataset']
            counts[dataset] += 1
            broad_support[level1, dataset] += 1
            lineage, state_id, independent, library, donor, depot = cells.get(cell_key, ('',) * 6)
            if state_id:
                if LINEAGES[lineage][0] != level1:
                    raise ValueError(f'Stage 86 and 88 broad labels disagree: {cell_key}')
                fine_seen.add(cell_key)
            yield {'cell_id': cell_key, 'source_cell_id': row['cell_id'], 'cohort': dataset,
                   'sample_id': row['sample_id'], 'library_id': library, 'donor_id': donor,
                   'depot': depot, 'level1_id': LEVEL1[level1], 'level1_label': level1,
                   'state_id': state_id, 'state_label': by_id[state_id]['unified_state'] if state_id else '',
                   'evidence_tier': by_id[state_id]['final_annotation_tier'] if state_id else 'level1_only',
                   'independent_state': independent}

    fields = ('cell_id', 'source_cell_id', 'cohort', 'sample_id', 'library_id', 'donor_id', 'depot',
              'level1_id', 'level1_label', 'state_id', 'state_label', 'evidence_tier', 'independent_state')
    write_rows(output / 'stage100_cell_annotations_v1.csv.gz', fields, atlas_rows())
    assert len(fine_seen) == len(cells) == 204250
    assert counts == {'CAP': 217328, 'GSE176171': 130511}
    write_rows(previous_file, dictionary[0].keys(), dictionary)
    write_rows(output / 'stage100_paired_depot_fractions_descriptive_v1.csv', paired_effects[0].keys(), paired_effects)
    broad = [{'level1_id': code, 'level1_label': label, **{
        f'{c}_nuclei': broad_support[label, c] for c in COHORTS}} for label, code in LEVEL1.items()]
    write_rows(output / 'stage100_level1_dictionary_v1.csv', broad[0].keys(), broad)
    manifest = {'release': 'adipose-reference-v1', 'core_states': 18, 'catalogued_states': len(dictionary),
                'nuclei_by_cohort': dict(counts), 'fine_annotated_nuclei': len(cells),
                'inputs_sha256': {str(p.relative_to(root).as_posix()): digest(p) for p in inputs}}
    (output / 'stage100_annotation_audit_v1.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    print(f'{sum(counts.values())} nuclei; {len(LEVEL1)} level 1 labels; {len(dictionary)} recorded states')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2])
    main(parser.parse_args().root)
