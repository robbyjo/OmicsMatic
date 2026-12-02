"""Compare both UCSC build directions against independent dbSNP SPDI placements on chromosome 22."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess

from compare_release import records,sha


def placements(snapshot,accession):
    matches=[p for p in snapshot["primary_snapshot_data"]["placements_with_allele"] if p["seq_id"]==accession]
    assert len(matches)==1
    alleles=[v["allele"]["spdi"] for v in matches[0]["alleles"]]
    pos=alleles[0]["position"]+1
    ref=alleles[0]["deleted_sequence"]
    assert all(a["position"]==pos-1 and a["deleted_sequence"]==ref for a in alleles)
    return pos,ref,sorted({a["inserted_sequence"] for a in alleles if a["inserted_sequence"]!=ref})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","picard","reference","out","java"):parser.add_argument("--"+key,type=Path,required=True)
    a=parser.parse_args()
    root=a.out.resolve();root.mkdir(exist_ok=False)
    refs=a.reference.resolve()
    report=json.loads((Path(__file__).resolve().parents[3]/"docs/literature/picard-liftover/CHR22-GCS.json").read_bytes())
    assert len(report["files"])==7 and all(v["full_generation_readback"] and sha(refs/n)==v["sha256"] for n,v in report["files"].items())
    samples={}
    fasta={}
    for build,accession in [("hg19","NC_000022.10"),("hg38","NC_000022.11")]:
        path=root/(build+".fa")
        data=gzip.decompress((refs/(build+".chr22.fa.gz")).read_bytes())
        path.write_bytes(data)
        header,sequence=data.split(b"\n",1)
        first=sequence.splitlines(keepends=True)[0]
        bases=b"".join(sequence.splitlines()).upper()
        assert header.strip()==b">chr22" and len(bases)=={"hg19":51304566,"hg38":50818468}[build]
        path.with_suffix(".dict").write_text(f"@HD\tVN:1.6\n@SQ\tSN:chr22\tLN:{len(bases)}\n",encoding="ascii")
        Path(str(path)+".fai").write_text(f"chr22\t{len(bases)}\t{len(header)+1}\t{len(first.rstrip())}\t{len(first)}\n",encoding="ascii")
        fasta[build]=path
        sample={}
        for ident in ("rs4680","rs73885319","rs60910145"):
            snapshot=json.loads((refs/(ident+".json")).read_bytes())
            assert str(snapshot["refsnp_id"])==ident[2:]
            pos,ref,alt=placements(snapshot,accession)
            assert bases[pos-1:pos-1+len(ref)].decode()==ref
            sample[ident]=(pos,ref,alt)
        samples[build]=sample
    outputs={}
    for source,target in [("hg19","hg38"),("hg38","hg19")]:
        direction=source+"To"+target[0].upper()+target[1:]
        vcf=root/(direction+".vcf")
        chain=refs/(direction+".over.chain.gz")
        header=f"##fileformat=VCFv4.2\n##contig=<ID=chr22,length={51304566 if source=='hg19' else 50818468}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        rows=[]
        for ident,(pos,ref,alt) in sorted(samples[source].items(),key=lambda v:v[1][0]):
            assert alt==samples[target][ident][2] and alt
            rows.append(f"chr22\t{pos}\t{ident}\t{ref}\t{','.join(alt)}\t.\tPASS\t.")
        vcf.write_text(header+"\n".join(rows)+"\n",encoding="ascii")
        out=root/direction
        cmd=[str(a.java),"-jar",str(a.jar.resolve()),"alignment-tools","--method","liftover-vcf","--input",str(vcf),"--reference",str(fasta[target]),
             "--chain",str(chain),"--picard",str(a.picard.resolve()),"--out",str(out),"--same-contig-only","true","--require-rsid","true","--memory-mb","1024"]
        result=subprocess.run(cmd,text=True,capture_output=True,timeout=180)
        assert result.returncode==0,(result.stderr,(out/"WARNINGS.md").read_text() if (out/"WARNINGS.md").exists() else "")
        accepted=records(out/"lifted.vcf")
        assert len(accepted)==3 and accepted==records(out/"study.vcf") and not records(out/"rejected.vcf") and not records(out/"study-excluded.vcf")
        direct=root/(direction+"-direct");direct.mkdir()
        subprocess.run([str(a.java),"-Xmx1024m","-jar",str(a.picard.resolve()),"LiftoverVcf","I="+str(vcf),"R="+str(fasta[target]),"CHAIN="+str(chain),
                        "O="+str(direct/"lifted.vcf"),"REJECT="+str(direct/"rejected.vcf"),"WRITE_ORIGINAL_POSITION=true"],check=True,capture_output=True,timeout=180)
        assert accepted==records(direct/"lifted.vcf") and not records(direct/"rejected.vcf")
        observed={}
        for row in accepted:
            chrom,pos,ident,ref,alt,*rest=row.split("\t")
            assert chrom=="chr22" and (int(pos),ref,alt.split(","))==samples[target][ident],(direction,ident)
            observed[ident]=dict(source_position=samples[source][ident][0],target_position=int(pos),ref=ref,alt=alt.split(","))
        assert set(observed)==set(samples[target])
        outputs[direction]=dict(records=observed,dbsnp_matches=3,direct_matches=3,rejections=0)
    (root/"comparison.json").write_text(json.dumps(outputs,indent=2)+"\n",encoding="utf8")
    print(json.dumps(outputs))


if __name__=="__main__":
    main()
