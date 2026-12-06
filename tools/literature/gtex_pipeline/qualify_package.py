"""Exercise the packaged GTEx CLI and verify source resources, formats and diagnostic behavior."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def validate(java, jar, dest, test_dir):
    dest.mkdir(parents=True, exist_ok=False)
    cases = {}
    with zipfile.ZipFile(jar) as z:
        for name, sha in {
                "aggregate_rsem_results.py":"a457d4dd2b5d3e459902a0b27e7b4a0534ba6e540c778f373995cdf17e824e67",
                "eqtl_prepare_expression.py":"38ae4fadb2c1b10d8ea9ee0f878c77ff99e5efe0cc3d626ee6e5c082a22c3f65"}.items():
            assert hashlib.sha256(z.read("org/jlinalg/omics/gtex-pipeline/"+name)).hexdigest()==sha
        for name in ("gtex-pipeline","pyqtl"):
            assert z.read("META-INF/licenses/"+name+".txt").startswith((b"Copyright",b"BSD"))

    def run(label,op,args,expected,warn=None):
        out = dest / label
        command = [str(java),"-jar",str(jar),"gtex-pipeline",op,*map(str,args),"--out",str(out)]
        proc = subprocess.run(command,capture_output=True,text=True,timeout=180)
        assert proc.returncode==expected,(label,proc.returncode,proc.stderr[-1400:])
        status = json.loads((out/"analysis-status.json").read_bytes())
        assert status["exit_code"]==expected
        if warn:
            assert warn in proc.stderr and warn in (out/"WARNINGS.md").read_text(),(label,proc.stderr)
        if expected:
            assert not list(out.glob("*.gz")) and not list(out.glob("*.parquet")) and not list(out.glob("*.tbi"))
        assert not (out/"scratch").exists() and not (out/"products").exists()
        cases[label] = {"exit":expected,"status":status["status"]}
        return out

    header = "gene_id\ttranscript_id(s)\texpected_count\tTPM\tFPKM\n"
    files = []
    for name, body in [("B.v1.genes.results","g2\tt2\t5.25\t3\t2\ng1\tt1\t1\t2\t1\n"),
                       ("A.genes.results","g1\tother\t6\t8\t7\ng3\tt3\t9.1\t5\t3\n")]:
        f=dest/name; f.write_text(header+body,encoding="utf-8"); files.append(f)
    rsem=dest/"input.list"; rsem.write_text("\n".join(map(str,files))+"\n")
    agg=["--rsem-list",rsem,"--columns","expected_count,TPM,FPKM","--chunk-size","1"]
    a=run("aggregate-native","aggregate-rsem",agg,0,"annotations are empty")
    with gzip.open(a/"gtex.rsem_genes_expected_count.txt.gz","rt") as f:
        assert f.read()=="gene_id\ttranscript_id(s)\tB\tA\ng2\tt2\t5.25\t\ng1\tt1\t1\t6\ng3\t\t\t9.1\n"
    pq=run("aggregate-parquet","aggregate-rsem",[*agg,"--parquet","true"],0)
    assert (pq/"gtex.rsem_genes_expected_count.parquet").read_bytes()[:4]==b"PAR1"
    no_python=dest/"missing-python"
    run("missing-aggregate-runtime","aggregate-rsem-original",[*agg,"--python",no_python],3,"SKIP3")
    run("missing-input-list","aggregate-rsem",["--rsem-list",dest/"absent","--columns","TPM"],3,"SKIP3")
    dup=dest/"duplicate.list";dup.write_text((str(files[0])+"\n")*2)
    run("duplicate-hdf-columns","aggregate-rsem",["--rsem-list",dup,"--columns","TPM"],2,"FAIL2")
    r=dest/"I.isoforms.results";r.write_text("transcript_id\tgene_id\tIsoPct\nT1\tG\t83.2\nT2\tG\t16.8\n")
    iso=dest/"iso.list";iso.write_text(str(r)+"\n")
    a=run("isoform-pct","aggregate-rsem",["--rsem-list",iso,"--columns","IsoPct"],0)
    with gzip.open(a/"gtex.rsem_transcripts_isopct.txt.gz","rt") as f:
        assert f.read().splitlines()==["transcript_id\tgene_id\tI","T1\tG\t83.2","T2\tG\t16.8"]
    samples=["S3","S1","S2"]
    features=["g"+str(i) for i in range(1,21)]
    lines=[]
    for i,feature in enumerate(features):
        lines.append(feature+"\t"+feature+"\t"+"\t".join(str(12+(i*k)%19) for k in (3,7,2)))
    body="#1.2\n20\t3\nName\tDescription\t"+"\t".join(samples)+"\n"+"\n".join(lines)+"\n"
    count=dest/"counts.gct"; tpm=dest/"tpm.gct"
    for f in (count,tpm):f.write_text(body)
    gtf=dest/"annotations.gtf";gtf.write_text("".join('chr1\tx\ttranscript\t%d\t%d\t.\t+\t.\tgene_id "%s"; gene_name "%s";\n'%(i*10+1,i*10+5,feature,feature) for i,feature in enumerate(features)))
    ids=dest/"map.tsv";ids.write_text("S1\tD1\nS2\tD2\nS3\tD3\n")
    prep=["--counts",count,"--tpm",tpm,"--gtf",gtf,"--sample-to-participant",ids]
    for mode in ("tmm","qn"):
        out=run("expression-"+mode,"prepare-expression",[*prep,"--normalization-method",mode],0)
        with gzip.open(out/"gtex.expression.bed.gz","rt") as f: rows=f.read().splitlines()
        assert len(rows)==21 and rows[0].split("\t")==["#chr","start","end","gene_id","D3","D1","D2"]
        assert rows[1].split("\t")[:4]==["chr1","0","1","g1"]
        assert (out/"gtex.expression.bed.gz.tbi").is_file()
    out=run("expression-parquet","prepare-expression",[*prep,"--parquet","true"],0)
    assert (out/"gtex.expression.bed.parquet").read_bytes()[:4]==b"PAR1"
    run("empty-selection","prepare-expression",[*prep,"--count-threshold","1000000"],0,"No expression rows")
    run("missing-preparation-runtime","prepare-expression-original",[*prep,"--python",no_python],3,"SKIP3")
    bad=dest/"bad.tsv";bad.write_text("S3\tD3\n")
    run("incomplete-mapping","prepare-expression",[*prep[:-1],bad],2,"FAIL2")
    help_text=subprocess.check_output([str(java),"-jar",str(jar),"gtex-pipeline","--help"],text=True)
    assert all(k in help_text for k in ("aggregate-rsem-original","prepare-expression-original","--sample-to-participant","--chunk-size"))
    suites=[ET.parse(p).getroot() for p in sorted(test_dir.glob("TEST-*Gtex*Test.xml"))]
    assert len(suites)>=2 and all(int(s.get(k,"0"))==0 for s in suites for k in ("errors","failures","skipped"))
    with jar.open("rb") as f: sha=hashlib.file_digest(f,"sha256").hexdigest()
    return {"status":"PASS","jar_bytes":jar.stat().st_size,"jar_sha256":sha,
            "java":subprocess.run([str(java),"-version"],capture_output=True,text=True,check=True).stderr.splitlines()[0],
            "tests":{s.get("name"):int(s.get("tests")) for s in suites},"windows_packaged_cases":cases,
            "upstream_commit":"728ea22d24361cf659e10dd0ff71e2faecbeab03","github_actions_used":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("java","jar","out","tests","report"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    report=validate(a.java.resolve(),a.jar.resolve(),a.out.resolve(),a.tests)
    a.report.parent.mkdir(parents=True,exist_ok=True)
    a.report.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report,sort_keys=True))
