"""Make a legacy-compatible copy of six GRCh38 WGS callsets without changing genotype evidence."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from filter_original import digest


def prepare(root):
    source=root/"archive"/"records"/"raw_calls"/"delly"
    dest=root/"prepared";dest.mkdir(exist_ok=True)
    samples={"colo829":"colo829bl","h1437":"h1437bl","h2009":"h2009bl","hcc1937":"hcc1937bl","hcc1954":"hcc1954bl","hg008":"hg008nd"}
    cohorts={};stats={}
    for tumor,normal in samples.items():
        raw=source/("grch38_"+tumor+"_ill_combine_tumourSpec.vcf.gz")
        prepared=dest/(tumor+".vcf");counts=Counter();types=Counter()
        with gzip.open(raw,"rt") as stream,prepared.open("w") as out:
            for line in stream:
                if line.startswith("#"):
                    if line.startswith("#CHROM"):
                        assert line.rstrip().split("\t")[9:]==[tumor,normal]
                    out.write(line)
                    continue
                row=line.rstrip("\n").split("\t"); fields=row[7].split(";")
                info=dict(p.split("=",1) if "=" in p else (p,True) for p in fields)
                assert info["SVMETHOD"]=="EMBL.DELLYv1.2.9"
                assert set("GT DR DV RR RV RC RCL RCR".split()).issubset(row[8].split(":"))
                kind=info["SVTYPE"];types[kind]+=1;counts["records"]+=1
                for name in ("SOMATIC","RDRATIO"):
                    counts["removed_"+name]+=name in info
                fields=[p for p in fields if p.split("=",1)[0] not in ("SOMATIC","RDRATIO")]
                if kind in ("DEL","INS") and "END" not in info:
                    assert set(row[3].upper()+row[4].upper()) <= set("ACGTN")
                    assert abs(len(row[3])-len(row[4]))==abs(int(info["SVLEN"]))
                    fields.append("END="+str(int(row[1])+len(row[3])-1))
                    counts["end_from_explicit_"+kind]+=1
                assert kind=="BND" or any(p.startswith("END=") for p in fields)
                row[7]=";".join(fields);out.write("\t".join(row)+"\n")
        cohorts[tumor]=dict(vcf=str(prepared.resolve()),source_vcf=str(raw.resolve()),tumor=tumor,normal=normal)
        stats[tumor]=dict(source_member=str(raw.relative_to(root/"archive"/"records")),source_sha256=digest(raw),prepared_sha256=digest(prepared),
                          counts=dict(counts),types=dict(types))
    (root/"cohorts.json").write_text(json.dumps(cohorts,indent=2)+"\n")
    archive=json.loads((root/"archive"/"release-members.json").read_bytes())
    assert all(archive["selected"][r["source_member"]]["sha256"]==r["source_sha256"] for r in stats.values())
    receipt=dict(status="PASS",source_doi=archive["doi"],source_bytes=archive["size"],source_md5=archive["md5"],source_sha256=archive["sha256"],
        release_evidence="GRCh38 Illumina somatic-selected cell-line files contain original tumor and matched normal genotypes and allele-support counts from EMBL.DELLYv1.2.9.",
        source_filter_compatibility="The historical 0.7.6 executable terminated before producing a valid result when given the pre-annotated public COLO829 callset. Its previous SOMATIC and RDRATIO result annotations are removed from each prepared copy.",
        coordinates="For sequence-resolved DEL and INS records lacking INFO/END, the prepared copy sets END=POS+length(REF)-1 after checking the supplied SVLEN against the REF/ALT length difference. BND retains its original representation.",
        cohorts=stats)
    (root/"FILTER-SOURCES.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    prepare(p.parse_args().root.resolve())
