"""Combine and verify public aggregate checks from the two independent paper-source comparisons."""
import argparse
from hashlib import sha256
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_bytes())


def compare(pich, fowler):
    a, b = read(pich), read(fowler)
    profiles = a['spectra']['comparisons']
    assert a['study_samples'] == 27 and a['software_version'] == '3.5.5'
    assert a['targeted_variant_table_rows'] == 175469
    assert [profiles[k]['targeted_SNVs'] for k in ['kidney', 'blood']] == [1942, 859]
    assert all(v['channels'] == 96 and v['NanoSeq_notebook_vs_published_plot'] > .995 and
               v['targeted_table_vs_notebook'] > .995 for v in profiles.values())
    assert b['enrolled'] == 70 and b['retained'] == 69 and b['external_controls'] == 31
    for k in ['Fig1d', 'Fig1f', 'ED1d', 'ED1e_plus_ED1f_vs_total_indel', 'ED1h_indel_SBS_ratio',
              'ED3_de_novo_signatures', 'ED4_deconvolved_signatures']:
        row = b['comparisons'][k]
        assert row['values'] == row['within_tolerance']
    assert b['comparisons']['ED1g']['within_tolerance'] == 68 and b['comparisons']['ED1g']['age']['exact'] == 69
    assert not a['historical_refit'] and not b['historical_refit']
    return dict(schema_version=1, status='PASS', scope='Aggregate validation of authentic published tables and plots. Documented source discrepancies are retained.', P036=a, P111=b,
                input_receipts_sha256=dict(P036=sha256(pich.read_bytes()).hexdigest(),
                                           P111=sha256(fowler.read_bytes()).hexdigest()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ['pich', 'fowler', 'out']:
        parser.add_argument('--' + field, type=Path, required=True)
    args = parser.parse_args()
    result = compare(args.pich, args.fowler)
    with args.out.open('x') as fp:
        json.dump(result, fp, indent=2)
        fp.write('\n')
