"""Describe retrievable source records used to verify the published human study classifications."""
import argparse
import hashlib
import json
from pathlib import Path
from shimao_sources import GWH, GENBASE


def sha(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def record(root):
    rows=json.loads((root/"recovered/records.json").read_bytes())
    south=json.loads((root/"p045-recovered/recover.json").read_bytes())
    return dict(P071=dict(project_endpoints=[GWH,GENBASE],assembler="tools/literature/haplogrep2/shimao_sources.py",
                          combined_fasta_sha256=sha(root/"recovered/assemblies.fasta"),
                          sources=[{k:r[k] for k in ("source","accession","url","bytes","sha256","length",
                                                     "normalized_sequence_sha256")} for r in rows]),
                P045=dict(ena=south["ena"],method=south["source_bam_check"],samtools=south["samtools"],
                          assembler="tools/literature/haplogrep2/southern_sources.py",
                          inputs=[{k:r[k] for k in ("run","source_bam","archive_bam_md5","archive_bam_bytes",
                                                     "archive_index_md5","index_bytes","region","reference_length","read_group")}
                                  for r in south["records"]],
                          mitochondrial_reads_from_selected_libraries=sum(r["mitochondrial_reads"] for r in south["records"]),
                          consensus={profile:dict(sha256=sha(root/("p045-recovered/"+profile+".fasta")),
                                            ambiguous_bases=sum(r["consensus"][profile]["n_bases"] for r in south["records"]),
                                            bases=sum(r["consensus"][profile]["length"] for r in south["records"]))
                                     for profile in south["profiles"]}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_bytes((json.dumps(record(a.root),indent=2)+"\n").encode())
