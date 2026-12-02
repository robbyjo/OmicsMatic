"""Exercise packaged Picard LiftoverVcf and direct 3.1.1 on the original release controls."""
import argparse
from collections import Counter
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def records(path):
    return [line for line in path.read_text(encoding="utf8").splitlines() if line and not line.startswith("#")]


def normalized(rows):
    out=[]
    for row in rows:
        fields=row.split("\t")
        fields[5]=str(Decimal(fields[5]).normalize()) if fields[5]!="." else "."
        fields[7]=";".join(sorted(fields[7].split(";")))
        out.append(fields)
    return out


def run(args):
    refs=args.reference.resolve()
    receipt=json.loads((Path(__file__).resolve().parents[3]/"docs/literature/picard-liftover/REFERENCE-GCS.json").read_bytes())
    assert all(v["full_generation_readback"] and sha(refs/n)==v["sha256"] for n,v in receipt["files"].items())
    root=args.out.resolve()
    root.mkdir(exist_ok=False)
    jar,picard=args.jar.resolve(),args.picard.resolve()
    java=str(args.java)
    cases=[]
    for name,expected in [("BiallelicIndels",(5,0)),("MultiallelicIndels",(2,0)),("FailingVariants",(3,0)),("MixedVariants",(4,0)),("MismatchingSnps",(3,1))]:
        gold={"MixedVariants":"vcfWithMixed","MismatchingSnps":"vcfWithFlippedAllelesNegativeChain"}.get(name)
        cases.append((name,"testLiftover"+name+".vcf","test.over.chain","dummy.reference.fasta",True,False,False,expected,gold))
    cases.extend([
        ("two-block","testLiftoverMismatchingSnps.vcf","test.two.block.over.chain","dummy.two.block.reference.fasta",True,False,False,(2,2),"vcfWithFlippedAlleles"),
        ("default","testLiftoverMismatchingSnps.vcf","test.over.chain","dummy.reference.fasta",False,False,True,None,None),
        ("original-annotations","testLiftoverBiallelicIndels.vcf","test.over.chain","dummy.reference.fasta",True,True,True,(5,0),None),
        ("positive-chain","testLiftoverMixedVariants.vcf","test.positive.over.chain","dummy.reference.fasta",False,True,True,None,None)])
    (root/"unmapped.chain").write_bytes((refs/"test.over.chain").read_bytes().replace(b"chr1",b"other",1))
    compressed=root/"input.vcf.gz"
    compressed.write_bytes(gzip.compress((refs/"testLiftoverMismatchingSnps.vcf").read_bytes(),mtime=0))
    cases.append(("all-rejected",str(compressed),str(root/"unmapped.chain"),"dummy.reference.fasta",False,False,True,(0,4),None))
    base=[java,"-jar",str(jar),"alignment-tools","--method","liftover-vcf","--memory-mb","384"]
    results={}
    for name,vcf,chain,ref,recover,original,index,expected,gold in cases:
        out=root/name
        direct=root/(name+"-direct")
        direct.mkdir()
        flags=lambda v:str(v).lower()
        cmd=[*base,"--input",str(refs/vcf),"--chain",str(refs/chain),"--reference",str(refs/ref),"--picard",str(picard),"--out",str(out)]
        extra=[("--recover-swapped","RECOVER_SWAPPED_REF_ALT",recover),("--original-position","WRITE_ORIGINAL_POSITION",original),
               ("--original-alleles","WRITE_ORIGINAL_ALLELES",original),("--create-index","CREATE_INDEX",index)]
        direct_args=[]
        for cli,option,value in extra:
            if name!="default":
                cmd.extend([cli,flags(value)])
                direct_args.append(option+"="+flags(value))
        completed=subprocess.run(cmd,capture_output=True,text=True,timeout=120)
        if completed.returncode:
            warning=out/"WARNINGS.md"
            raise AssertionError((name,completed.stderr,warning.read_text() if warning.exists() else ""))
        subprocess.run([java,"-Xmx384m","-jar",str(picard),"LiftoverVcf","I="+str(refs/vcf),"R="+str(refs/ref),"CHAIN="+str(refs/chain),
                        "O="+str(direct/"lifted.vcf"),"REJECT="+str(direct/"rejected.vcf"),*direct_args],check=True,capture_output=True,timeout=120)
        pair=[records(out/f) for f in ("lifted.vcf","rejected.vcf")]
        counts=tuple(map(len,pair))
        assert (out/"lifted.vcf.idx").exists()==index
        for f,rows in zip(("lifted.vcf","rejected.vcf"),pair):
            assert rows==records(direct/f),(name,f)
            assert (out/f).read_text().splitlines()==(direct/f).read_text().splitlines(),(name,f,"header")
        if expected:assert counts==expected,(name,counts)
        if gold:
            for kind,rows in zip(("lift","reject"),pair):assert normalized(rows)==normalized(records(refs/(gold+"."+kind+".vcf"))),(name,kind)
        if original:assert all("OriginalStart=" in row.split("\t")[7] for row in pair[0])
        status=json.loads((out/"analysis-status.json").read_bytes())["status"]
        if counts[1] or recover:assert status=="completed-with-warnings" and (out/"WARNINGS.md").is_file()
        result=(out/"results.tsv").read_text().splitlines()[-1].split("\t")
        assert list(map(int,result))==[sum(counts),*counts]
        results[name]=dict(input=sum(counts),accepted=counts[0],rejected=counts[1],direct_headers_and_records_equal=True,
                           published_expected_pair=gold,filter_counts=dict(Counter(row.split("\t")[6] for row in pair[1])))
    # Source chr2 maps to a differently named target. Both independent exclusions overlap on one record.
    study=root/"study-input"
    study.mkdir()
    (study/"target.fa").write_text(">chr1\nACGTACGTACGT\n>chrX\nACGTACGTACGT\n",encoding="ascii",newline="\n")
    (study/"target.dict").write_text("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:12\n@SQ\tSN:chrX\tLN:12\n",encoding="ascii")
    (study/"remap.chain").write_text("chain 12 chr1 12 + 0 12 chr1 12 + 0 12 1\n12\n\nchain 12 chr2 12 + 0 12 chrX 12 + 0 12 2\n12\n",encoding="ascii")
    variants=[("chr1",1,"custom;rs1"),("chr1",5,"."),("chr2",1,"rs2"),("chr2",5,"custom")]
    vcf_header="##fileformat=VCFv4.2\n##contig=<ID=chr1,length=12>\n##contig=<ID=chr2,length=12>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    (study/"input.vcf").write_text(vcf_header+"".join(f"{c}\t{pos}\t{ident}\tA\tG\t.\tPASS\t.\n" for c,pos,ident in variants),encoding="ascii")
    study_sets={}
    for name,options,kept in [("same-contig",["--same-contig-only","true"],[0,1]),("has-rsid",["--require-rsid","true"],[0,2]),
                              ("combined",["--same-contig-only","true","--require-rsid","true"],[0])]:
        out=root/name
        cmd=[*base,"--input",str(study/"input.vcf"),"--chain",str(study/"remap.chain"),"--reference",str(study/"target.fa"),
             "--picard",str(picard),"--out",str(out),*options]
        result=subprocess.run(cmd,capture_output=True,text=True,timeout=120)
        assert result.returncode==0,(name,result.stderr,(out/"WARNINGS.md").read_text())
        upstream=records(out/"lifted.vcf")
        assert [row.split("\t")[2] for row in upstream]==[row[2] for row in variants]
        assert records(out/"study.vcf")==[v for i,v in enumerate(upstream) if i in kept]
        assert records(out/"study-excluded.vcf")==[v for i,v in enumerate(upstream) if i not in kept]
        assert "study-excluded.vcf" in (out/"WARNINGS.md").read_text()
        study_sets[name]={"accepted_identifiers":[variants[i][2] for i in kept],"excluded_count":4-len(kept)}
    failures={}
    for name,change,code in [("missing-runtime",{"picard":root/"missing.jar"},3),("wrong-runtime",{"picard":refs/"test.over.chain"},3),
        ("missing-java",{"java":root/"missing-java"},3),("missing-target-contig",{"input":refs/"testLiftoverUsingMissingContig.vcf","chain":refs/"test.over.badContig.chain"},2),
        ("missing-reference",{"reference":root/"absent.fa"},2),("invalid-min-match",{"min-match":"1.1"},2)]:
        options=dict(input=refs/"testLiftoverBiallelicIndels.vcf",chain=refs/"test.over.chain",reference=refs/"dummy.reference.fasta",picard=picard,out=root/name)
        options.update(change)
        result=subprocess.run(base+[v for k,val in options.items() for v in ("--"+k,str(val))],capture_output=True,text=True,timeout=120)
        assert result.returncode==code,(name,result.stdout,result.stderr)
        assert (root/name/"WARNINGS.md").stat().st_size>80 and not any((root/name/n).exists() for n in ("results.tsv","lifted.vcf","rejected.vcf"))
        failures[name]=code
    report=dict(cases=results,study_filters=study_sets,negative_controls=failures,jar_sha256=sha(jar),picard_sha256=sha(picard),source_commit=receipt["commit"],
                reference_files_verified=len(receipt["files"]),upstream_test="src/test/java/picard/util/LiftoverVcfTest.java")
    (root/"comparison.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print(json.dumps(dict(cases=len(results),negative_controls=len(failures),accepted=sum(v["accepted"] for v in results.values()),rejected=sum(v["rejected"] for v in results.values()))))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","picard","reference","out","java"):parser.add_argument("--"+key,type=Path,required=True)
    run(parser.parse_args())
