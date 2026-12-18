"""Construct a retrospective mouse chromosome placement check from deposited assemblies.

Use the published final FASTAs and Supplementary Table 13. The original unplaced
TLC queries and pre-curation scaffolds are unavailable. Do not interpret this as
an exact reconstruction or use it to override Hi-C evidence.
"""
import argparse
import csv
import gzip
import hashlib
import re
import sys
from pathlib import Path


ASSEMBLIES = {
    "c57": ("GCA_964188535.1", 77242, "23ad3b8999105174da86b106d623992bec57390580158a2dd816f349e3e2113a"),
    "cast": ("GCA_964188545.1", 77261, "d061a7211d19ac22d1b0a71db743780612be975a07eaed46c509e280c69bac86")
}
WORKBOOK = "5cce26644fbab49e9289c5d73d90cc51e4557bd71060a8475bdf04b657d2fc00"


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024**2), b''):
            h.update(block)
    return h.hexdigest()


def coordinates(path, strain):
    import openpyxl
    if digest(path) != WORKBOOK:
        raise ValueError("Use original P164 supplement 41588_2025_2367_MOESM3_ESM.xlsx")
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        off = 0 if strain == 'c57' else 5
        values = {}
        for row in wb['ST13'].iter_rows(min_row=5, max_row=23, values_only=True):
            chrom, start, end = map(int, row[off:off+3])
            if not 0 < start < end:
                raise ValueError("Invalid centromere coordinates")
            values[chrom] = (start, end)
        if sorted(values) != list(range(1, 20)):
            raise ValueError("Missing autosomes")
        return values
    finally:
        wb.close()


def chromosomes(path, required):
    with gzip.open(path, 'rb') as f:
        name, sequence = None, bytearray()
        for line in f:
            if line.startswith(b'>'):
                if name in required:
                    yield name, sequence
                name, sequence = line[1:].split()[0].decode('ascii'), bytearray()
            elif name in required:
                sequence.extend(line.strip())
        if name in required:
            yield name, sequence


def record(out, name, seq):
    out.write(('>'+name+'\n').encode('ascii'))
    for i in range(0, len(seq), 4096):
        out.write(seq[i:i+4096]+b'\n')


def split(args):
    accession, first, checksum = ASSEMBLIES[args.strain]
    if digest(args.genome) != checksum:
        raise ValueError("Check compressed NCBI FASTA for "+accession)
    coords = coordinates(args.supplement, args.strain)
    names = {f"OZ{first+i-1:06d}.1": i for i in coords}
    args.out.mkdir()
    seen = set()
    with (args.out/'targets.fa').open('xb') as targets, (args.out/'queries.fa').open('xb') as queries, \
            (args.out/'selection.tsv').open('x') as log:
        table = csv.writer(log, delimiter='\t', lineterminator='\n')
        table.writerow(['target', 'chromosome', 'start_st13', 'end_st13', 'gap_start0', 'decision', 'query'])
        for name, seq in chromosomes(args.genome, names):
            chrom = names[name]
            start, end = coords[chrom]
            if name in seen or end > len(seq):
                raise ValueError("Check chromosome "+name)
            seen.add(name)
            # The first 100-N run is selected independently of alignment outcomes.
            gap = next((m.start() for m in re.finditer(b'[Nn]{100,}', seq[:end+1])
                        if m.end()-m.start() == 100 and m.end() <= end), None)
            label = 'NO_GAP' if gap is None else 'PROXIMAL' if gap < start else 'TEST'
            query = 'terminal_'+name if label == 'TEST' else '-'
            table.writerow([name, chrom, start, end, gap if gap is not None else '-', label, query])
            if label == 'TEST':
                record(queries, query, seq[:gap])
                # Exclude the entire query and gap from the deposited target.
                record(targets, name, seq[gap+100:])
            else:
                record(targets, name, seq)
    if seen != set(names):
        raise ValueError("Missing deposited chromosomes")


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--strain', required=True, choices=ASSEMBLIES)
    for field in ['genome', 'supplement', 'out']:
        p.add_argument('--'+field, required=True, type=Path)
    try:
        split(p.parse_args())
    except (FileNotFoundError, PermissionError, ImportError) as error:
        print('SKIP3. Restore authorized inputs and openpyxl or skip the check.', error, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError) as error:
        print('FAIL2. Verify the inputs, discard incomplete outputs and use a fresh folder.', error, file=sys.stderr)
        sys.exit(2)
