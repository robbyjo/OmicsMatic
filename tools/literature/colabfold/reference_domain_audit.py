"""Pin the public domain-search inputs and compare alignment depths to ColabFold 1.5.5."""

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def alignment_counts(path):
    lines = path.read_text().splitlines()
    if lines[0] != "#301,195\t1,1":
        raise ValueError("Expected the recorded human JAG1 and NOTCH2 chain boundaries")
    seen = set()
    counts = Counter()
    for header, sequence in zip(lines[1::2], lines[2::2], strict=True):
        if not header.startswith(">"):
            raise ValueError("Missing sequence header")
        key = (header, sequence)
        if key in seen:
            continue
        seen.add(key)
        aligned = "".join(c for c in sequence if not c.islower())
        if len(aligned) != 496:
            raise ValueError("Incorrect alignment width")
        mask = tuple(any(c != "-" for c in part) for part in (aligned[:301], aligned[301:]))
        counts[mask] += 1
    return {"serialized_rows": (len(lines)-1)//2, "unique_header_and_sequence": len(seen),
            "both_chains": counts[True, True], "JAG1_only": counts[True, False],
            "NOTCH2_only": counts[False, True], "empty": counts[False, False]}


def audit(args):
    directory = args.search
    alignment = directory / "original/P232_domains.a3m"
    result = json.loads((directory / "result.json").read_text())
    counts = alignment_counts(alignment)
    upstream = subprocess.check_output([str(args.runtime_python), "-I", "-c",
        "from pathlib import Path; import json,sys; from colabfold.batch import unserialize_msa; "
        "u,p,s,c,_=unserialize_msa([Path(sys.argv[1]).read_text()],[]); "
        "print(json.dumps(dict(unpaired=[len(x.splitlines())//2 for x in u], "
        "paired=[len(x.splitlines())//2 for x in p], lengths=list(map(len,s)), copies=c)))",
        str(alignment)], text=True)
    parsed = json.loads(upstream.strip().splitlines()[-1])
    if (parsed["unpaired"] != [counts["JAG1_only"], counts["NOTCH2_only"]] or
        parsed["paired"] != [counts["both_chains"]] * 2 or
        parsed["lengths"] != [301, 195] or parsed["copies"] != [1, 1] or
        counts["empty"] or counts["serialized_rows"] != result["records"]):
        raise ValueError("The independent header/occupancy audit and released reader disagree")
    files = {
        "P232_domains.a3m": (alignment, "ColabFold 1.5.5 unpaired_paired serialization"),
        "P232_domains.fasta": (directory / "P232_domains.fasta", "Canonical human reference-domain reconstruction"),
        "input.json": (directory / "input.json", "Sequence selection and request provenance"),
        "unpaired-response.tar.gz": (directory / "original/P232_domains_env/out.tar.gz", "Original unpaired MMseqs2 service response"),
        "paired-response.tar.gz": (directory / "original/P232_domains_pairgreedy/out.tar.gz", "Original paired MMseqs2 service response"),
        "config.json": (directory / "original/config.json", "Original ColabFold batch configuration")}
    for accession in ("P78504", "Q04721"):
        files[accession+".json"] = (args.metadata / (accession+".json"),
            "https://rest.uniprot.org/uniprotkb/"+accession+".json (field-selected feature metadata)")
    for entity in (1, 2):
        name = f"5UK5-{entity}.json"
        files[name] = (args.metadata/name, f"https://data.rcsb.org/rest/v1/core/polymer_entity/5UK5/{entity}")
    sys.path.insert(0, str(args.mirror_source.resolve()))
    from study_lock import mirror
    with tempfile.TemporaryDirectory(dir=directory.parent) as staging:
        root = Path(staging)
        rows = []
        for name, (source, role) in files.items():
            os.link(source, root/name)
            with source.open("rb") as handle:
                digest = hashlib.file_digest(handle, "sha256").hexdigest()
            rows.append(dict(name=name, source=role, bytes=source.stat().st_size, sha256=digest))
        if rows[0]["sha256"] != result["a3m_sha256"]:
            raise ValueError("The original A3M differs from its completed search record")
        rows = mirror(root, rows, "fhs-data", "joehanes/omicsmatic/references/colabfold/P232-domain-msa-v1")
    report = dict(status="PASS", input=result, occupancy=counts, upstream_1_5_5=parsed,
                  counts_include_query=True, objects=len(rows), total_bytes=sum(r["bytes"] for r in rows),
                  references=rows)
    args.out.write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("search", "metadata", "runtime-python", "mirror-source", "out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    audit(parser.parse_args())
