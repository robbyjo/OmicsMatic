# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic VCF cases for the historical CrossMap 0.2.7 array comparison."""

# chr1 has two blocks [0,12) and [15,29), plus a second alignment at [6,9).
# chr2 maps to reverse chrX coordinates [44,60) in the forward FASTA.
CHAIN = """chain 900 chr1 64 + 0 29 chr5 64 + 8 36 1
12 3 2
14

chain 200 chr1 64 + 6 9 chrX 64 + 1 4 2
3

chain 800 chr2 64 + 4 20 chrX 64 - 4 20 3
16
"""
FASTA = """>chr5
ACAGTGCTgatcTTAG
tAAGccgtGATCACTG
CACgcatcGGCAGATA
ACAAGTGGTCAGTGCA
>chrX
TTCAGAAAGCGTGACA
GGGCTACGTTCAAGGA
GGTCGACTTGCACTGA
TCTCTAggaATTCTGA
"""
FAI = "chr5\t64\t6\t16\t17\nchrX\t64\t80\t16\t17\n"

HEADER = """##fileformat=VCFv4.2
##INFO=<ID=SRC,Number=1,Type=String,Description="Synthetic record label">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\ttwo
"""

# Every accepted and rejected record stays in input order. The last triple
# gives the expected output CHROM, POS and REF, chosen by hand. ALT never
# changes in this version, including on the minus strand.
CASES = (
    ("1", 1, "A", "T", "C", "0/1", "1/1", ("5", 9, "G")),
    ("1", 2, "B", "C", "A", "0/0", "./.", None),            # target REF equals ALT
    ("1", 3, "C", "G", "T,C", "1/2", "0/2", ("5", 11, "T")),  # compares entire ALT
    ("1", 4, "D", "T", "TTC", "1/1", "0/1", ("5", 12, "C")),
    ("1", 6, "E", "G", "A", "0/1", "0/0", ("5", 14, "T")),
    ("1", 7, "F", "A", "G", "1/1", "./.", None),             # two chains
    ("1", 9, "G", "T", "C", "./.", "0/0", None),
    ("1", 10, "H", "T", "G", "0/1", "0/1", ("5", 18, "A")),
    ("1", 11, "I", "GACT", "G", "0/1", "1/1", ("5", 19, "AG")),  # clipped on right
    ("1", 12, "J", "ACTGC", "A", "0/1", "1/1", None),      # two blocks of one chain
    ("1", 13, "K", "C", "A", "0/0", "1/1", None),           # in gap
    ("1", 14, "L", "TGCA", "T", "./.", "0/1", ("5", 23, "GT")),  # clipped on left
    ("1", 16, "M", "C", "T", "1/1", "0/0", ("5", 23, "G")),
    ("1", 25, "N", "ACT", "A", "1/1", "0/1", ("5", 32, "GCA")),  # FASTA line break
    ("1", 29, "O", "T", "A", "0/0", "./.", ("5", 36, "G")),
    ("chr1", 30, "P", "T", "A", "0/0", "1/1", None),       # prefix sticks even on failure
    ("2", 5, "Q", "G", "A", "0", "1", ("chrX", 60, "T")),  # do not complement A
    ("chr2", 6, "R", "GTA", "G", "1", ".", ("chrX", 57, "AAT")),
    ("2", 19, "S", "TCCA", "T", ".", "0", ("chrX", 45, "CT")),  # reverse clip
    ("2", 20, "T", "C", "A", "1", "0", ("chrX", 45, "C")),
    ("2", 21, "U", "C", "G", "0", ".", None),               # past reverse block
    ("3", 1, "V", "G", "T", "0/1", "./.", None),            # absent chromosome
)


def _record(case, lifted=False):
    chrom, pos, label, ref, alt, one, two, target = case
    if lifted:
        chrom, pos, ref = target
    return "\t".join((chrom, str(pos), label, ref, alt, "41.50", "PASS", "SRC=" + label, "GT", one, two))


def write(root):
    """Create all four inputs without platform newline conversion or overwrites."""
    vcf = HEADER + "".join(_record(case) + "\n" for case in CASES)
    for name, data in (("input.vcf", vcf), ("chain.txt", CHAIN), ("target.fa", FASTA), ("target.fa.fai", FAI)):
        with (root / name).open("xb") as out:
            out.write(data.encode("ascii"))


def _compare(path, expected):
    actual = [line for line in path.read_bytes().decode("ascii").splitlines() if not line.startswith("#")]
    if len(actual) != len(expected):
        raise AssertionError(f"{path.name} expected {len(expected)} records, found {len(actual)}")
    for index, (got, want) in enumerate(zip(actual, expected), 1):
        if got != want:
            raise AssertionError(f"{path.name} record {index} expected {want!r}, found {got!r}")


def check(root, mapped, unmapped):
    """Check both record streams exactly, independent of runtime-specific header lines."""
    _compare(root / "input.vcf", [_record(c) for c in CASES])
    accepted = [_record(c, True) for c in CASES if c[-1] is not None]
    rejected = [_record(c) for c in CASES if c[-1] is None]
    _compare(mapped, accepted)
    _compare(unmapped, rejected)
    return dict(total=len(CASES), mapped=len(accepted), unmapped=len(rejected))
