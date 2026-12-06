"""Exercise the original R custom-trinucleotide background using the released whole-human-genome counts."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from original_compare import numeric_table
from original_control import run


def main():
    import os
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["work","runtime","jar","qualified","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();q=a.qualified.resolve();q.mkdir();env=dict(os.environ,PATH=str(a.runtime.resolve())+":"+os.environ["PATH"])
    upstream=a.runtime.resolve()/"nanoseq_results_plotter.R"
    match=re.search(r'genome_counts\[c\(("ACA".*?)\)\]\s*=\s*c\((.*?)\)',upstream.read_text(),re.S)
    if match is None:raise ValueError("Pinned upstream counts not found")
    names=re.findall(r'"([ACGT]{3})"',match[1]);counts=[int(v) for v in match[2].replace("\n","").split(",")]
    if len(names)!=32 or len(set(names))!=32 or len(counts)!=32:raise ValueError("Unexpected public source table")
    fixture=q/"contexts.tsv";fixture.write_text("".join(k+"\t"+str(v)+"\n" for k,v in reversed(list(zip(names,counts)))))
    original=a.work.resolve()/"positive/gather/tmpNanoSeq/post"
    run([upstream,original,q/"upstream",fixture],q,env,"original")
    packaged=q/"packaged"
    run(["java","-jar",a.jar.resolve(),"nanoseq","burden","--variants",original/"variants.csv","--contexts",original/"pyrvsmask.csv",
         "--burdens",original/"burdens.csv","--genome-contexts",fixture,"--out",packaged],q,env,"packaged-run")
    fields=["mut_burden.tsv","obs_burdens.pre_vs_post_masking.tsv","trint_counts_and_ratio2genome.tsv","trint_subs_obs_corrected.tsv"]
    checked={}
    for name in fields:
        x=q/("upstream."+name)
        if x.read_bytes()!=(original/("original."+name)).read_bytes():raise ValueError("Shuffled whole-genome table changed the source default")
        checked[name]=numeric_table(x,packaged/name)
    with a.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    result=dict(status="PASS",jar_sha256=sha,reference="32 reverse-ordered absolute human genome counts in the pinned original R source",
                source_total=sum(counts),all_four_original_default_tables_byte_identical=True,tables=checked)
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")


if __name__=="__main__":main()
