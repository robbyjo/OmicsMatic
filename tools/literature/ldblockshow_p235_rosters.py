"""Construct both source-plausible P235 high-coverage reference rosters in VCF order."""
import argparse
import csv
import gzip
import json
from pathlib import Path

GROUPS = {"AFR":"ACB ASW ESN GWD LWK MSL YRI", "AMR":"CLM MXL PEL PUR",
          "EAS":"CDX CHB CHS JPT KHV", "EUR":"CEU FIN GBR IBS TSI",
          "SAS":"BEB GIH ITU PJL STU"}


def prepare(refs, dest):
    dest.mkdir(exist_ok=True,parents=True)
    pops={pop:group for group,codes in GROUPS.items() for pop in codes.split()}
    with (refs/"igsr2013.ped").open() as f:
        origin={r["Individual ID"]:r["Population"]for r in csv.DictReader(f,delimiter="\t")}
    pedigree={}
    for line in (refs/"pedigree.txt").read_text().splitlines()[1:]:
        sid,f,m,sex=line.split()
        assert sid not in pedigree
        pedigree[sid]=(f,m)
    with gzip.open(refs/"P235-region.vcf.gz","rt") as f:
        samples=next(line.rstrip().split("\t")[9:]for line in f if line.startswith("#CHROM"))
    assert len(samples)==len(set(samples))==3202 and set(samples)==set(pedigree)
    counts={}
    with (dest/"panel.tsv").open("w", encoding="utf8", newline="\n")as out:
        out.write("sample\tpop\tsuper_pop\tcomplete_trio_child\n")
        for sid in samples:
            out.write(f"{sid}\t{origin[sid]}\t{pops[origin[sid]]}\t{int(all(x!='0' for x in pedigree[sid]))}\n")
    for tag in ("all","exclude_trio_children"):
        counts[tag]={}
        for sup in GROUPS:
            subset=[sid for sid in samples if pops[origin[sid]]==sup and
                    (tag=="all" or not all(x!="0" for x in pedigree[sid]))]
            (dest/(tag+"-"+sup+".txt")).write_text("\n".join(subset)+"\n")
            counts[tag][sup]=len(subset)
    return counts


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("refs",type=Path);p.add_argument("dest",type=Path);p.add_argument("counts",type=Path)
    a=p.parse_args();a.counts.write_text(json.dumps(prepare(a.refs,a.dest),indent=2)+"\n")
