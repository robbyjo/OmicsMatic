"""Collect independent, final-package DeepRiPe score comparisons on complete input tables."""
import argparse
import json
from pathlib import Path


def collect(directory):
    names = ['hdf', 'raw', 'parquet', 'paper', 'mbnl1-chain', 'p238-chain', 'study-chain']
    receipts = {name: json.loads((directory / (name + '-final.json')).read_bytes()) for name in names}
    producers = {r['jar_sha256'] for r in receipts.values()}
    assert len(producers) == 1 and all(r['status'] == 'PASS' for r in receipts.values())
    cases = {case: r['comparisons'] for case, r in receipts.items()}
    for group in cases.values():
        for table in group.values():
            assert table['all_ordered_identifiers_and_source_channels_equal']
            assert table['all_raw_signed_and_absolute_scores_equal']
            assert table['score_observations'] == table['present'] + table['missing']
    hdf = cases['hdf']
    for strand, n in [('plus',10842),('minus',11278)]:
        row = hdf[strand]
        assert row['variants'] == row['released_rows_with_any_abs_delta_at_least_0_25'] == n
        assert row['score_observations'] == 201 * n and not row['source_has_altscore']
    assert hdf['threshold_before_channel_selection']['selected_qki_rows_below_threshold'] == 1534
    assert cases['p238-chain']['predictions']['score_observations'] == 24708
    assert cases['mbnl1-chain']['predictions']['score_observations'] == 4
    assert cases['study-chain']['workbook_chain']['score_observations'] == 62196
    assert cases['paper']['CMC']['score_observations'] + cases['paper']['BGVEX']['score_observations'] == 62196
    assert cases['parquet']['author_parquet']['score_observations'] == 208981*8
    return {'status':'PASS','jar_sha256':producers.pop(),'cases':cases,
            'scope':{'hdf':'Independent released chromosome 21 human annotations, signed ALT minus REF on the source strand. The alternate raw probability is absent.',
                     'raw':'DeepRVAT versioned software test tables.',
                     'parquet':'Randomly generated DeepRVAT quick-start fixture. It supplies a schema and transport control.',
                     'paper':'Complete P238 published query-allele score tables. Per-row labels are preserved.',
                     'prediction_chains':'All final-package original predictions on the fixed observed panels, including independent assembly, genome reference and source strand.',
                     'workbook_chain':'All study-workbook query scores, including original cohort, sheet and row.'}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,required=True)
    parser.add_argument('--receipt',type=Path,required=True)
    args = parser.parse_args()
    args.receipt.write_text(json.dumps(collect(args.directory),indent=2)+'\n')
