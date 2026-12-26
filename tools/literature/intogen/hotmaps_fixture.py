"""Generate small synthetic inputs for the IntOGen v2023 HotMAPS scripts.

Use an isolated bgreference cache with 4096 uppercase C bases on chromosome 1.
All identifiers, coordinates and structures are artificial. The PDB files are
linear C-alpha traces for distance tests, with no physical interpretation.
"""
import gzip
import json
import sqlite3
from contextlib import closing
from pathlib import Path


RESIDUES = 60
CHROMOSOME_LENGTH = 4096
LIFT_OFFSET = 100
# Gene, PDB ID, first genomic base (hg19), observed codon numbers.
# Each observation is in a separate sample. At 3.8 A spacing a radius of 10 A
# includes two positions in each direction. ALPHA has a tight three-site group.
# In contrast, the isolated sites in DELTA and EPSILON have unit density.
# The reference correction script emits a group only on reaching the next one.
# Keep ZULU as an actual final group to expose this omission in comparisons.
STRUCTURES = (
    ("ALPHA", "sy01", 101, (20, 20, 21, 21, 22, 22)),
    ("BETA", "sy02", 501, (11, 11, 11, 11, 11)),
    ("DELTA", "sy03", 901, (17,)),
    ("EPSILON", "sy04", 1301, (32,)),
    ("GAMMA", "sy05", 1701, (12, 12, 12, 13, 13, 13, 44, 44, 44, 45, 45, 45)),
    ("ZULU", "sy06", 2101, (58,)),
)


def _write(path, text):
    data = text.encode("ascii")
    if path.suffix == ".gz":
        data = gzip.compress(data, mtime=0)
    with path.open("xb") as stream:
        stream.write(data)


def _pdb(pdb_id):
    lines = [f"HEADER    SYNTHETIC SPATIAL CONTROL                           {pdb_id.upper()}"]
    for i in range(1, RESIDUES + 1):
        x = 3.8 * (i - 1)
        lines.append(f"ATOM  {i:5d}  CA  PRO A{i:4d}    {x:8.3f}{0:8.3f}{0:8.3f}"
                     "  1.00  0.00           C  ")
    return "\n".join(lines + ["TER", "END", ""])


def fixtures(root: Path):
    """Write a single-cohort reference, two reciprocal chains and matched VEP/MAF."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    data = root / "hotmaps"
    lift = root / "liftover"
    for target in (data, lift, root / "hg19", root / "TEST.in.maf", root / "TEST.parsed.tsv", root / "signature.json"):
        if target.exists() or target.is_symlink():
            raise FileExistsError(target)
    data.mkdir()
    (data / "pdb").mkdir()
    lift.mkdir()
    (root / "hg19").mkdir()
    _write(root / "hg19" / "chr1.txt", "C" * CHROMOSOME_LENGTH)

    # The chain covers the complete small source chromosome. Translating by a
    # nonzero offset catches incorrect chain direction and double projection.
    n, offset = CHROMOSOME_LENGTH, LIFT_OFFSET
    hg19 = f"chr1 {n} + 0 {n}"
    hg38 = f"chr1 {n+offset} + {offset} {n+offset}"
    _write(lift / "hg19ToHg38.over.chain.gz", f"chain 100 {hg19} {hg38} 1\n{n}\n\n")
    _write(lift / "hg38ToHg19.over.chain.gz", f"chain 100 {hg38} {hg19} 1\n{n}\n\n")
    _write(root / "signature.json", json.dumps({"CCC>T": 1.0}) + "\n")

    maf = ["Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
           "Tumor_Seq_Allele2\tTumor_Sample_Barcode\tVariant_Classification\tTranscript_ID\tHGVSp_Short"]
    vep = ["#Uploaded_variation\tLocation\tSTRAND\tSYMBOL\tFeature\tConsequence\tAmino_acids\tProtein_position"]
    info = ["pdb_id\tchain\thugo\tmodel\tpath\tdescription"]
    coordinates = []
    with closing(sqlite3.connect(data / "mupit_database.db")) as db, db:
        # Python 2 map_maf_to_structure joins seqRes directly into text. Integer
        # genomic coordinates allow both equality queries and codon concatenation.
        db.execute("CREATE TABLE Genome2PDB (PDBId TEXT, seqRes TEXT, chr TEXT, "
                   "pos1 INTEGER, pos2 INTEGER, pos3 INTEGER, PRIMARY KEY (PDBId, seqRes))")
        db.execute("CREATE TABLE PDB_Info (pdbId TEXT PRIMARY KEY, hugo TEXT, modbase_filtered INTEGER)")
        for gene, pdb_id, start, observations in STRUCTURES:
            key = pdb_id + "_A"
            transcript = "TX" + gene
            db.execute("INSERT INTO PDB_Info VALUES (?, ?, 1)", (key, gene))
            _write(data / "pdb" / (pdb_id + ".pdb"), _pdb(pdb_id))
            info.append(f"{pdb_id}\tA\t{gene}\t0\t{pdb_id}.pdb\t{gene}")
            coordinates.append(f"1\t{start}\t{start + 3 * RESIDUES - 1}\t+\t{pdb_id}\tA")
            for codon in range(1, RESIDUES + 1):
                p = start + 3 * (codon - 1)
                db.execute("INSERT INTO Genome2PDB VALUES (?, ?, 'chr1', ?, ?, ?)",
                           (key, str(codon), p, p + 1, p + 2))
            for codon in observations:
                # A central C>T converts CCC (Pro) to CTC (Leu).
                pos = start + 3 * (codon - 1) + 1
                sample = f"S{len(maf):03d}"
                maf.append(f"{gene}\t1\t{pos}\t{pos}\tC\tT\t{sample}\tMissense_Mutation\t"
                           f"{transcript}\tp.P{codon}L")
                projected = pos + offset
                vep.append(f"v{len(vep)}__{sample}__C__T__{projected}\t1:{projected}\t1\t"
                           f"{gene}\t{transcript}\tmissense_variant\tP/L\t{codon}")

    _write(root / "TEST.in.maf", "\n".join(maf) + "\n")
    _write(root / "TEST.parsed.tsv", "\n".join(vep) + "\n")
    _write(data / "fully_described_pdb_info.txt", "\n".join(info) + "\n")
    _write(data / "coordinates.txt.gz", "\n".join(coordinates) + "\n")
