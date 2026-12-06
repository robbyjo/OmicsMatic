"""Check public human exome study summaries against the authors' sources and GRCh38."""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from openpyxl import load_workbook


class Reference:
    def __init__(self, path):
        self.file = path.open('rb')
        self.contigs = {}
        for row in Path(str(path) + '.fai').read_text().splitlines():
            name, length, offset, width, line, *_ = row.split('\t')
            self.contigs[name] = tuple(map(int, (length, offset, width, line)))

    def seq(self, chrom, pos, n):
        length, offset, width, line = self.contigs[chrom]
        assert pos > 0 and pos + n - 1 <= length
        a, b = pos - 1, pos + n - 2
        start = offset + a // width * line + a % width
        end = offset + b // width * line + b % width
        self.file.seek(start)
        sequence = self.file.read(end - start + 1).replace(b'\n', b'').decode().upper()
        assert len(sequence) == n
        return sequence


def write_intervals(path, dictionary, intervals):
    """Write the chromosomes and order of the pinned official Picard sequence dictionary."""
    headers = []
    order = {}
    with dictionary.open() as source:
        for line in source:
            if not line.startswith('@'):
                break
            headers.append(line)
            if line.startswith('@SQ'):
                name = re.search(r'\tSN:([^\t\n]+)', line).group(1)
                order[name] = len(order)
    targets = sorted(set(intervals), key=lambda row: (order[row[0]], *row[1:]))
    with path.open('x') as out:
        out.writelines(headers)
        for chrom, start, end in targets:
            print(chrom, start, end, '+', f'{chrom}:{start}-{end}', sep='\t', file=out)
    return len(targets)


def overlap_report(interval_list, features):
    """Count full, partial and absent REF spans; retain overlapping target intervals."""
    spans = defaultdict(list)
    with interval_list.open() as source:
        for line in source:
            if not line.startswith('@'):
                chrom, start, end, *_ = line.split('\t')
                spans[chrom].append((int(start), int(end)))
    merged, starts = {}, {}
    for chrom, rows in spans.items():
        blocks = []
        for left, right in sorted(rows):
            if blocks and blocks[-1][1] + 1 >= left:
                blocks[-1] = (blocks[-1][0], max(blocks[-1][1], right))
            else:
                blocks.append((left, right))
        merged[chrom] = blocks
        starts[chrom] = [start for start, _ in blocks]
    totals = Counter()
    for chrom, pos, end in features:
        i = bisect_right(starts[chrom], end) - 1
        if i < 0 or merged[chrom][i][1] < pos:
            totals['absent'] += 1
        elif merged[chrom][i][0] <= pos and merged[chrom][i][1] >= end:
            totals['fully_contained'] += 1
        else:
            totals['partial'] += 1
    return dict(totals)


def p168(refs, genome, out, dictionary):
    workbook = load_workbook(refs / 'P168-tables.xlsx', read_only=True, data_only=True)
    source = iter(workbook['ST9'].values)
    for _ in range(3):
        next(source)
    headers = next(source)
    rows = [dict(zip(headers, row)) for row in source]
    workbook.close()
    grouped = defaultdict(list)
    protein_ids, ids, intervals = set(), set(), defaultdict(set)
    error = []
    for row in rows:
        kind = row['Type']
        assert kind in ('exonic', 'imputed')
        variant = row['Variant ID']
        chrom, position, a, b = variant.split('_')
        chrom = chrom if chrom.startswith('chr') else 'chr' + chrom
        position = int(position)
        reported_chrom = str(row['Chromsome'])
        assert chrom == 'chr' + ('X' if reported_chrom == '23' else reported_chrom)
        assert position == row['Position (hg38)']
        assert {a, b} == {row['OA'], row['EA']} and all(re.fullmatch('[ACGT]+', allele) for allele in (a, b))
        matches = [allele for allele in (a, b) if genome.seq(chrom, position, len(allele)) == allele]
        grouped[kind].append(dict(n=row['N'], chromosome_23_is_X=reported_chrom == '23', oa_is_first=row['OA'] == a,
                                  first_is_reference=a in matches, second_is_reference=b in matches,
                                  reference_matches_both=len(matches) == 2,
                                  no_matching_reference=not matches, is_indel=len(a) != len(b)))
        # Workbook ID is chromosome_position_allele1_allele2. Use its first allele for the footprint;
        # prefix-anchored insertions/deletions can match the reference sequence for both strings.
        intervals[kind].add((chrom, position, position + len(a) - 1))
        protein_ids.add(row['Seer ID'])
        ids.add(variant)
        chi = float(row['CHISQ'])
        if chi > 0:
            from scipy.special import log_ndtr
            logp = -(math.log(2) + log_ndtr(-math.sqrt(chi))) / math.log(10)
            error.append(float(abs(logp - row['LOG10P'])))
    by_type = {}
    for kind, items in sorted(grouped.items()):
        by_type[kind] = dict(rows=len(items), individuals=dict(Counter(x['n'] for x in items)),
                             distinct_variant_ids=len({r['Variant ID'] for r in rows if r['Type'] == kind}),
                             unique_spans=write_intervals(out / f'P168-{kind}.interval_list', dictionary, intervals[kind]),
                             **{key:sum(x[key] for x in items) for key in items[0] if key != 'n'})
    print('P168', {k:(v['rows'],v['no_matching_reference']) for k,v in by_type.items()})
    assert len(rows) == len(error) == 1217 and len(ids) == 1016 and len(protein_ids) == 978
    return dict(associations=len(rows), distinct_reported_loci=len(ids), protein_groups=len(protein_ids),
                by_type=by_type, beta_absolute_gt_1=sum(abs(r['BETA']) > 1 for r in rows),
                significant_at_p_8_7e_minus_12=sum(r['LOG10P'] > -math.log10(8.7e-12) for r in rows),
                published_three_or_more_supporting_peptides=1026,
                table_three_or_more_supporting_peptides=sum(r['Number supporting peptides'] >= 3 for r in rows),
                chi_square_to_log10p=dict(rows=len(error), max_absolute_difference=max(error),
                                         rows_within_0_002=sum(d <= .002 for d in error)),
                study_CRAM_gVCF_replay='SKIP: Genes & Health controlled-access genomic inputs'), intervals


CODE = dict(zip((''.join(triplet) for triplet in product('TCAG', repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
AMINO = dict(zip('A C D E F G H I K L M N P Q R S T V W Y'.split(),
                 'Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr'.split()))
COMP = str.maketrans('ACGT', 'TGCA')


def p230(refs, genome, out, dictionary):
    xml = ET.parse(refs / 'P230-article.xml')
    table = next(t for t in xml.iter('table-wrap') if 'Clinical findings in individuals with heterozygous de novo' in ''.join(t.itertext()))
    r = [[''.join(cell.itertext()).strip() for cell in row] for row in table.findall('.//tr')]
    transcript = next(row for row in r if 'NM_003883.4' in row[0])[1:]
    protein = next(row for row in r if 'NP_003874.2' in row[0])[1:]
    assert len(transcript) == len(protein) == 6
    models = json.loads((refs / 'P230-hg38-RefSeq.json').read_bytes())['ncbiRefSeqCurated']
    model, = (v for v in models if v['name'] == 'NM_003883.4')
    assert model['strand'] == '-' and model['chrom'] == 'chr5'
    starts = map(int, model['exonStarts'].rstrip(',').split(','))
    ends = map(int, model['exonEnds'].rstrip(',').split(','))
    coding_positions = []
    for a, b in zip(starts, ends):
        coding_positions.extend(range(max(a, model['cdsStart']) + 1, min(b, model['cdsEnd']) + 1))
    coding_positions.reverse()
    dna = ''.join(genome.seq('chr5', n, 1) for n in coding_positions).translate(COMP)
    protein_sequence = ''.join(CODE[dna[i:i+3]] for i in range(0,len(dna),3))
    independent_protein = ''.join((refs / 'P230-HDAC3-protein.fa').read_text().splitlines()[1:])
    assert protein_sequence == independent_protein + '*'
    clinvar = json.loads((refs / 'P230-clinvar-summary.json').read_bytes())['result']
    identities = Counter()
    intervals = set()
    for n, (cdna, consequence) in enumerate(zip(transcript, protein), 1):
        match = re.fullmatch(r'c\.(\d+)([ACGT])>([ACGT])', cdna)
        c = int(match[1]) - 1
        old, new = match[2], match[3]
        assert dna[c] == old
        codon = c // 3 * 3
        mutated = dna[codon:c] + new + dna[c+1:codon+3]
        assert consequence == f'p.{AMINO[CODE[dna[codon:codon+3]]]}{c//3+1}{AMINO[CODE[mutated]]}'
        g = coding_positions[c]
        old_genomic, new_genomic = old.translate(COMP), new.translate(COMP)
        assert genome.seq('chr5',g,1) == old_genomic
        intervals.add(('chr5',g,g))
        identities['exact_clinvar_HGVS_title'] += any(cdna+' ' in clinvar[i]['title'] or cdna+' (' in clinvar[i]['title'] for i in clinvar['uids'])
        if n in (1, 2):
            # Manual transcription of the published forward genomic product in Figure S1 (PDF page 2).
            shown = {1: ('TGCAGAGATGYGCCTGTGTAA', 'C'), 2: ('ATTGTCTGGCRGATCTGGTCC', 'G')}[n]
            template = genome.seq('chr5',g-10,21)
            assert template == shown[0][:10] + shown[1] + shown[0][11:]
            assert old_genomic == shown[1] and set((old_genomic,new_genomic)) == {'Y':set('CT'),'R':set('AG')}[shown[0][10]]
            identities['matching_Sanger_parent_sequences'] += 2
            identities['matching_Sanger_proband_basecodes'] += 1
    assert len(intervals) == 6
    write_intervals(out / 'P230.interval_list', dictionary, intervals)
    return dict(reported_heterozygous_de_novo=6, full_reference_protein_length=len(independent_protein),
                transcript_and_genomic_reference_matches=6, translated_missense_matches=6,
                clinvar_gene_snapshot_records=len(clinvar['uids']), **identities,
                historical_trio_read_replay='SKIP: trio reads, alignments and per-sample calls not provided in public paper release'), intervals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--broad-resources', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    resources = {k: args.broad_resources / f'exome_{k}_regions.v1.interval_list' for k in ('calling','evaluation')}
    genome = Reference(args.sources / 'genome.fa')
    try:
        lead, groups = p168(args.sources, genome, args.out, resources['calling'])
        hdac, loci = p230(args.sources, genome, args.out, resources['calling'])
    finally:
        genome.file.close()
    overlaps = {key:{k:overlap_report(path, spans) for k,path in resources.items()}
                for key,spans in [('P168-exonic',groups['exonic']),('P168-imputed',groups['imputed']),('P230',loci)]}
    receipt = dict(schema_version=1, status='PASS', P168=lead, P230=hdac, released_coordinate_overlap=overlaps,
                   public_interval_reference_sha256={k:sha256(p.read_bytes()).hexdigest() for k,p in resources.items()})
    (args.out / 'aggregate.json').write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
