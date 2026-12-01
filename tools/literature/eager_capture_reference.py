"""Independently verify the complete saved EAGER capture fixture; never run GATK.

Uses Python's decimal arithmetic, gzip CRC checks and full-row SHA256. Expected
values are checked, never refreshed by this script.
"""
from collections import Counter
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / 'src/test/resources/org/jlinalg/workflow/eager-capture'


def verify():
    source = json.loads((FIXTURE / 'SOURCE.json').read_text(encoding='utf8'))
    expected = json.loads((FIXTURE / 'EXPECTED.json').read_text(encoding='utf8'))
    for name, pin in source['source_files'].items():
        raw = (FIXTURE / name).read_bytes()
        assert len(raw) == pin['bytes'], name
        assert hashlib.sha256(raw).hexdigest() == pin['sha256'], name
    reference = ''.join(line for line in (FIXTURE / 'inputs/fasta.fasta').read_text().splitlines()
                        if not line.startswith('>')).upper()
    assert len(reference) == expected['reference_bases'] == 16770
    total = 0
    for sample, wanted in expected['samples'].items():
        counts = dict.fromkeys(['rows', 'snp_rows', 'no_alternate_rows', 'multiallelic_rows',
                               'no_call_rows', 'missing_quality_rows', 'missing_numeric_tokens',
                               'zero_ad_positive_depth_rows'], 0)
        genotypes, filters, digest = Counter(), Counter(), hashlib.sha256()
        with gzip.open(FIXTURE / f'genotyping/{sample}.unifiedgenotyper.vcf.gz', 'rt', encoding='utf8') as stream:
            for line in stream:
                if line.startswith('#'):
                    continue
                row = line.rstrip('\n').split('\t')
                counts['rows'] += 1
                assert row[0] == 'NC_007596.2' and int(row[1]) == counts['rows']
                assert row[3].upper() == reference[counts['rows'] - 1]
                alleles = [] if row[4] == '.' else row[4].split(',')
                counts['snp_rows' if alleles else 'no_alternate_rows'] += 1
                counts['multiallelic_rows'] += len(alleles) > 1
                if row[5] == '.':
                    counts['missing_quality_rows'] += 1
                else:
                    quality = Decimal(row[5])
                    assert quality.is_finite() and quality >= 0
                data = dict(zip(row[8].split(':'), row[9].split(':'), strict=True))
                genotypes[data['GT']] += 1
                filters[row[6]] += 1
                counts['no_call_rows'] += data['GT'] in ('./.', '.|.')
                for key in ('AD', 'DP', 'GQ', 'PL'):
                    counts['missing_numeric_tokens'] += data.get(key, '').split(',').count('.')
                if 'AD' in data and '.' not in data['AD'] and data.get('DP', '.') != '.':
                    counts['zero_ad_positive_depth_rows'] += sum(map(int, data['AD'].split(','))) == 0 and int(data['DP']) > 0
                digest.update(('\t'.join(row) + '\n').encode('utf8'))
        assert counts['rows'] == len(reference)
        for key, value in counts.items():
            assert wanted[key] == value, (sample, key, value, wanted[key])
        assert wanted['genotypes'] == dict(genotypes)
        assert wanted['filters'] == dict(filters)
        assert wanted['ordered_rows_sha256'] == digest.hexdigest()
        stats = {}
        for line in (FIXTURE / f'bcftools/stats/{sample}.vcf.stats').read_text().splitlines():
            if line.startswith('SN\t'):
                _, population, label, value = line.split('\t')
                assert population == '0' and label not in stats
                stats[label] = int(value)
        assert wanted['original_bcftools_counts'] == stats
        assert stats['number of records:'] == counts['rows']
        assert stats['number of SNPs:'] == counts['snp_rows']
        assert stats['number of no-ALTs:'] == counts['no_alternate_rows']
        total += counts['rows']
    assert total == expected['original_total_rows'] == 50310
    reads = changed = 0
    with gzip.open(FIXTURE / 'inputs/QC_VARIANT.complete-windows.fastq.gz', 'rt', encoding='utf8') as stream:
        while header := stream.readline():
            sequence, plus, quality = (stream.readline().rstrip('\n') for _ in range(3))
            assert header.rstrip('\n') == f'@QCVAR_{reads}' and plus == '+' and quality == 'I' * 75
            wanted = reference[reads:reads + 75]
            if reads <= 1000 < reads + 75:
                offset = 1000 - reads
                wanted = wanted[:offset] + 'A' + wanted[offset + 1:]
                changed += 1
            assert sequence == wanted
            reads += 1
    assert (reads, changed, reference[1000]) == (16696, 75, 'T')
    print(json.dumps(dict(status='PASS_COMPLETE_SAVED_CAPTURE_REFERENCE', samples=3,
                          rows=total, source_file_pins=len(source['source_files']),
                          synthetic_reads=reads, original_runtime_executed=False)))


if __name__ == '__main__':
    verify()
