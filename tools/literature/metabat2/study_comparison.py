"""Compare direct and wrapped MetaBAT2 output to every submitted Danish contig, sequence and assembly label."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re

from study_prepare import fasta
from study_quality import paper_metrics


def file_sha(path):
    return sha256(path.read_bytes()).hexdigest()


def tsv(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def partition(truth, bins):
    """Count errors among actually binned pairs; report every unbinned record separately."""
    cells=defaultdict(lambda:[0,0])
    for name,(sample,bases) in truth.items():
        k=(sample,bins.get(name,0));cells[k][0]+=1;cells[k][1]+=bases
    cats=Counter()
    for a,b in combinations(bins,2):
        cats[(truth[a][0]==truth[b][0],bins[a]==bins[b])]+=1
    n=len(truth);nassigned=len(bins)
    return dict(total_contigs=n,total_bp=sum(b for _,b in truth.values()),binned=nassigned,
                binned_bp=sum(truth[name][1] for name in bins),withheld=n-nassigned,
                withheld_bp=sum(truth[name][1] for name in truth if name not in bins),
                emitted_bins=len(set(bins.values())),source_mags=len(set(a for a,_ in truth.values())),
                all_pairs=n*(n-1)//2,pairs_with_both_assigned=nassigned*(nassigned-1)//2,
                pair_counts_assigned=dict(same_source_same_bin=cats[True,True],same_source_split=cats[True,False],
                                         different_source_same_bin=cats[False,True],different_source_different_bin=cats[False,False]),
                by_source_and_output=[dict(source=sample,output_bin=k,contigs=v[0],bases=v[1])
                                      for (sample,k),v in sorted(cells.items())])


def compare_case(name,soil,direct,pack):
    truth_rows=tsv(soil/"truth.tsv")
    expected={r["sequence"]:(r["accession"],int(r["length"])) for r in truth_rows if name=="pooled" or r["accession"]==name}
    sequences={head.split()[0]:seq for head,seq in fasta(soil/(name+".fa"))}
    assert set(sequences)==set(expected)
    original,wrapped=direct/"bins",pack/"bins"
    srcfiles={f.name for f in original.iterdir() if f.is_file()}
    assert srcfiles=={f.name for f in wrapped.iterdir() if f.is_file()} and {"bin","bin.unbinned.fa"}<=srcfiles
    assert all((original/f).read_bytes()==(wrapped/f).read_bytes() for f in srcfiles)
    src_labels={}
    for line in (original/"bin").read_text().splitlines():
        key,v=line.split("\t");assert key not in src_labels;src_labels[key]=int(v)
    assert set(src_labels)==set(expected)
    actual={}
    for file in sorted(original.iterdir()):
        m=re.fullmatch(r"bin\.(\d+)\.fa",file.name)
        if not m:continue
        label=int(m[1])
        for h,seq in fasta(file):
            key=h.split()[0]
            assert key not in actual and seq==sequences[key] and src_labels[key]>0
            actual[key]=label
    skipped={}
    for h,seq in fasta(original/"bin.unbinned.fa"):
        key=h.split()[0];assert key not in skipped and seq==sequences[key] and src_labels[key]==0
        skipped[key]=len(seq)
    assert set(actual).isdisjoint(skipped) and set(actual)|set(skipped)==set(expected)
    rows=tsv(pack/"bin-contigs.tsv")
    assert len(rows)==len(actual)
    for r in rows:
        k=r["contig"]
        assert int(r["output_bin"])==actual[k] and int(r["original_internal_cluster"])==src_labels[k] and int(r["length"])==len(sequences[k])
    summary=tsv(pack/"bin-summary.tsv")
    for r in summary:
        keys=[k for k,l in actual.items() if str(l)==r["output_bin"]]
        assert len(keys)==int(r["contigs"]) and sum(len(sequences[k]) for k in keys)==int(r["bases"])
    assert json.loads((pack/"analysis-status.json").read_bytes())["exit_code"]==0
    return dict(case=name,direct_vs_packaged_files_byte_identical=len(srcfiles),all_source_sequence_bytes_exact=True,
                saved_label_rows=len(src_labels),normalized_rows_exact=len(rows),emitted_summary_rows_exact=len(summary),
                source_label_to_printed_bin={str(src_labels[k]):v for k,v in actual.items()},**partition(expected,actual))


def main():
    p=ArgumentParser(description=__doc__)
    for key in ("jar","soil","refs","direct","packaged","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    inp=json.loads((a.soil/"inputs.json").read_bytes())
    assert all(r["all_reference_lengths_match"] for r in inp["assemblies"])
    cases={n:compare_case(n,a.soil,a.direct/n,a.packaged/n) for n in ["pooled",*[r["accession"] for r in inp["assemblies"]]]}
    source=(a.refs/"P054-author-recovery.md").read_text()
    assert "--percentIdentity 97" in source and "-t 10 -m 1500 -s 100000 --saveCls" in source
    metadata=json.loads((a.refs/"P054-Zenodo.json").read_bytes())
    src_files=[r["key"] for r in metadata["files"]]
    assert "MFD.ilm_mag.tar.gz" in src_files and not any("depth" in f.lower() or "coverage" in f.lower() for f in src_files)
    for name in ("P054-source-tree.json","P054-nitrifier-tree.json"):
        tree=json.loads((a.refs/name).read_bytes());assert not tree["truncated"]
    report=dict(status="PASS",jar_sha256=file_sha(a.jar),release="2.12.1",P037=paper_metrics(a.refs/"P037-supplement-tables1-5.xlsx"),
                P054=dict(published_depth_identity_percent=97,published_min_contig=1500,published_min_bin=100000,
                published_source_threads=10,reconstruction_threads=1,reconstruction_seed=31,
                reconstructed_depth_inputs=0,prebin_depth_verified=False,full_study_reproduction=False,
                input_contigs=inp["contigs"],input_bases=inp["base_pairs"],source_assemblies=inp["assemblies"],
                original_megahit_ids_and_accessions_verified=inp["contigs"],independent_gtdb_assembly_fields_equal=3*len(inp["assemblies"]),
                pooled=cases.pop("pooled"),isolated=list(cases.values()),publisher_deposit_files=src_files))
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
