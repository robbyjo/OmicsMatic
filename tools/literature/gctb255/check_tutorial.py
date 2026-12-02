"""Independent row-by-row check of the published chromosome 22 SBayesRC control."""
import argparse
import collections
import hashlib
import json
import math
from pathlib import Path


def records(path, expected):
    with path.open() as source:
        columns = source.readline().split()
        if columns != expected.split():
            raise ValueError(f'Unexpected columns in {path.name}')
        for raw in source:
            yield dict(zip(columns, raw.split(), strict=True))


def check(tutorial):
    gwas = {r['SNP']: r for r in records(tutorial / 'data/sim.ma', 'SNP A1 A2 FREQ BETA SE P N')}
    reference = records(tutorial / 'ldm/snp.info', 'Chrom ID Index GenPos PhysPos A1 A2 A1Freq N Block')
    weights = records(tutorial / 'fit.snpRes', 'Index Name Chrom Position A1 A2 A1Frq A1Effect SE VarExplained PEP Pi1 Pi2 Pi3 Pi4 Pi5 PIP')
    counts = collections.Counter()
    pip_delta = mixture_delta = 0.0
    for index, (ld, snp) in enumerate(zip(reference, weights, strict=True), start=1):
        name = ld['ID']
        if (name, ld['Chrom'], ld['PhysPos'], str(index)) != (snp['Name'], snp['Chrom'], snp['Position'], snp['Index']):
            raise ValueError(f'Axis mismatch at {name}')
        pair = snp['A1'], snp['A2']
        if pair != (gwas[name]['A1'], gwas[name]['A2']):
            raise ValueError(f'GWAS allele mismatch at {name}')
        counts['reversed_relative_to_ld'] += pair == (ld['A2'], ld['A1'])
        numeric = [float(snp[k]) for k in ('A1Frq','A1Effect','SE','VarExplained','PEP','Pi1','Pi2','Pi3','Pi4','Pi5','PIP')]
        if not all(map(math.isfinite,numeric)) or not all(0 <= p <= 1 for p in numeric[4:]):
            raise ValueError(f'Invalid values for {name}')
        counts['rows'] += 1
        counts['nonzero_printed_effects'] += numeric[1] != 0
        counts['positive_pip_despite_zero_printed_effect'] += numeric[1] == 0 and numeric[-1] > 0
        pip_delta = max(pip_delta, abs(1 - numeric[5] - numeric[-1]))
        mixture_delta = max(mixture_delta, abs(sum(numeric[5:10]) - 1))
    if counts['rows'] != len(gwas) or counts['rows'] != 15878 or pip_delta > 1.1e-6 or mixture_delta > 5e-6:
        raise ValueError('Tutorial population or posterior consistency differs')
    fields = ['Parameter','Annotation','Mean','SD','PostProbAboveZero']
    undefined = [r for r in records(tutorial/'fit.parSetRes', ' '.join(fields))
                 if any(not math.isfinite(float(r[k])) for k in fields[2:])]
    return dict(counts=dict(counts), maximum_pip_error=pip_delta, maximum_mixture_sum_error=mixture_delta,
                supplemental_rows_with_undefined_values=undefined,
                original_snp_output_sha256=hashlib.sha256((tutorial/'fit.snpRes').read_bytes()).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tutorial', type=Path)
    print(json.dumps(check(parser.parse_args().tutorial), indent=2, allow_nan=False))
