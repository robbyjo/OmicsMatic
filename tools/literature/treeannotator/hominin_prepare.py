"""Wrap four author-deposited, already filtered MrBayes Newick samples in losslessly translatable NEXUS syntax."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
from zipfile import ZipFile

CASES = ("dembo", "flores", "naledi", "sediba")
ROOT = "HansPueschel-Hominin-div-time-evolution-24454b9/"
ZIP_SHA = "8d758e3f9f45c18926090bf10b881520d36e32d1ca1835895c657ae85be45059"
LEAF = re.compile(rb"(?<=[(,])([^():,]+)(?=:)")


def prepare(source, output):
    if hashlib.sha256(source.read_bytes()).hexdigest() != ZIP_SHA:
        raise ValueError("Published ZIP checksum differs")
    output.mkdir(parents=True, exist_ok=False)
    result = {}
    with ZipFile(source) as zipped:
        for case in CASES:
            source_name = case + "_post_tc_trees.txt"
            raw = zipped.read(ROOT + source_name)
            lines = raw.splitlines()
            if len(lines) != 9002:
                raise ValueError("Unexpected number of published samples in " + source_name)
            taxa = sorted(LEAF.findall(lines[0]))
            if len(taxa) != 25 or len(set(taxa)) != len(taxa):
                raise ValueError("Unexpected first-tree taxa in " + source_name)
            ids = {name:str(i).encode() for i, name in enumerate(taxa, 1)}
            expected = Counter(taxa)
            n = output / (case + ".trees")
            (output / source_name).write_bytes(raw)
            (output / (case + ".con.tre")).write_bytes(zipped.read(ROOT + case + ".con.tre"))
            with n.open("xb") as out:
                out.write(b"#NEXUS\nBegin trees;\nTranslate\n")
                out.write(b",\n".join(ids[name] + b" " + name for name in taxa) + b";\n")
                for i, line in enumerate(lines):
                    if not line.endswith(b";") or Counter(LEAF.findall(line)) != expected:
                        raise ValueError("Inconsistent labeled taxa or incomplete tree at " + str(i))
                    numbered = LEAF.sub(lambda m: ids[m[1]], line)
                    restored = LEAF.sub(lambda m: taxa[int(m[1]) - 1], numbered)
                    if restored != line:
                        raise ValueError("NEXUS labels failed exact round trip")
                    out.write(b"tree STATE_" + str(i).encode() + b" = [&R] " + numbered + b"\n")
                out.write(b"End;\n")
            result[case] = dict(source_member=ROOT + source_name, original_sha256=hashlib.sha256(raw).hexdigest(),
                                nexus_sha256=hashlib.sha256(n.read_bytes()).hexdigest(), trees=len(lines), taxa=len(taxa),
                                lossless_newick_round_trips=len(lines))
    (output/"preparation.json").write_text(json.dumps(result, indent=2)+"\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prepare(args.archive, args.output)
