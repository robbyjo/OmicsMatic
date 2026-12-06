"""Request the two published human domain families through ColabFold's original MSA-only command."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

TARGETS = [
    ("P78504", 34, 334, "9e09344716f80e5ff5d1f913ca90061a26fdaaf4f8836649f84bd66c1dbd4aa5"),
    ("Q04721", 298, 492, "5c8f5b6440bac3e2b67ad896078aad514be41af2632116e225d863068420541a")
]


def sha(text):
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--uniprot",required=True,type=Path)
    cli.add_argument("--runtime",required=True,type=Path)
    cli.add_argument("--out",required=True,type=Path)
    args=cli.parse_args()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    chains,selection=[],[]
    for accession,start,end,digest in TARGETS:
        record=json.loads((args.uniprot/(accession+".json")).read_text())
        seq=record["sequence"]["value"]
        if record["primaryAccession"]!=accession or sha(seq)!=digest:
            raise ValueError("Restore the recorded human UniProt sequence for "+accession)
        chains.append(seq[start-1:end])
        selection.append(dict(accession=accession,start=start,end=end,reference_sequence_sha256=digest,
                              selected_sequence_sha256=sha(chains[-1])))
    query=out/"P232_domains.fasta"
    query.write_text(">P232_domains\n"+":".join(chains)+"\n")
    request=dict(paper="P232",basis="A fresh reference-domain reconstruction. The paper specifies domains, but gives no exact sequence endpoints or historical A3M.",
                 source_release="1.5.5",selection=selection,genome="Homo sapiens",mode="mmseqs2_uniref_env",pairing="unpaired_paired",
                 public_service="https://api.colabfold.com",query_sha256=hashlib.sha256(query.read_bytes()).hexdigest())
    (out/"input.json").write_text(json.dumps(request,indent=2)+"\n")
    command=[str(args.runtime/"python/bin/colabfold_batch"),str(query),str(out/"original"),
             "--msa-only","--data",str(args.runtime/"data"),"--msa-mode","mmseqs2_uniref_env","--pair-mode","unpaired_paired"]
    with (out/"upstream.log").open("w") as log:
        run=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT)
    if run.returncode:
        raise RuntimeError("The original MSA request failed. Inspect upstream.log.")
    alignment=out/"original/P232_domains.a3m"
    lines=alignment.read_text().splitlines()
    if lines[0] != "#301,195\t1,1" or "".join(chains) not in lines or sum(line.startswith(">") for line in lines)<2:
        raise ValueError("The original server did not return a multi-sequence A3M for the two requested public domain sequences")
    summary=dict(status="PASS",**request,a3m_sha256=hashlib.sha256(alignment.read_bytes()).hexdigest(),
                 records=sum(line.startswith(">") for line in lines),alignment_bytes=alignment.stat().st_size)
    (out/"result.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    main()
