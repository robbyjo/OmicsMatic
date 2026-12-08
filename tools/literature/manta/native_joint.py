"""Verify all three original Manta 1.4.0 joint germline products against bcftools."""
import argparse
import json
import subprocess
from pathlib import Path

from native_demo import sha, table, source_data, expected_support


def main(jar,inputs,out):
    out.mkdir()
    records={}
    for source in ["diploidSV","candidateSV","candidateSmallIndels"]:
        inp=inputs/(source+".vcf.gz");hdr,rows=source_data(inp)
        loci=subprocess.check_output(["bcftools","query","-f","%CHROM\t%POS\t%INFO/END\t%ID\t%INFO/SVTYPE\t%FILTER\n",str(inp)],text=True)
        typed=[(c,int(p),int(end),i,t,f) for c,p,end,i,t,f in (r.split("\t") for r in loci.splitlines())]
        assert len(typed)==len(rows) and all(r[4] in {"DEL","INS"} for r in typed)
        # A BED window covering the public source extraction, and its independently called 567-bp deletion's interior.
        for label,region,mode,filt in [("all",("chr21",0,48129895),"breakpoints","all"),
                                    ("pass",("chr21",0,48129895),"breakpoints","pass"),
                                    ("interior",("chr21",11036300,11036400),"span","all"),
                                    ("insertion_right",("chr21",10837258,10837259),"breakpoints","all")]:
            chrom,start,stop=region
            expected=set()
            for c,p,e,i,t,f in typed:
                if c!=chrom or filt=="pass" and f!="PASS":continue
                if start<p<=stop or start<e<=stop or (mode=="span" and t=="DEL" and p<=stop and e>start):expected.add(i)
            name=source+"-"+label;bed=out/(name+".bed");bed.write_text(f"{chrom}\t{start}\t{stop}\t{label}\n")
            dest=out/name
            with (out/(name+".log")).open("w") as log:
                subprocess.run(["java","-jar",str(jar),"manta","review-loci","--vcf",str(inp),"--targets",str(bed),
                                "--out",str(dest),"--filter",filt,"--match",mode],check=True,stdout=log,stderr=subprocess.STDOUT)
            assert (dest/"candidates.vcf").read_text().splitlines()==hdr+[r for r in rows if r.split("\t")[2] in expected]
            support=table(dest/"support.tsv")
            assert [list(r.values()) for r in support]==expected_support(inp,expected)
            summary=table(dest/"summary.tsv")[0]
            assert int(summary["selected_records"])==len(expected) and int(summary["unresolved"])==0
            records[name]=dict(inputs=len(rows),selected=len(expected),support_rows=len(support),
                               output_sha256=sha(dest/"candidates.vcf"),evidence_sha256=sha(dest/"evidence.tsv"))
    assert records["candidateSV-all"]["selected"]==78 and records["candidateSmallIndels-all"]["selected"]==70
    assert records["diploidSV-pass"]["selected"]==5 and records["diploidSV-interior"]["selected"]>=1
    result=dict(status="PASS",jar_sha256=sha(jar),caller="Manta 1.4.0",sample_ids=["HG00096","HG00097"],
                sources={f.name:sha(f) for f in inputs.glob("*.vcf.gz")},profiles=records)
    (out/"NATIVE-JOINT.json").write_text(json.dumps(result,indent=2)+"\n")
    print("All",len(records),"germline reviews matched original allele, filter, position and read-support evidence.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","inputs","out"):parser.add_argument(key,type=Path)
    a=parser.parse_args();main(a.jar,a.inputs,a.out)
