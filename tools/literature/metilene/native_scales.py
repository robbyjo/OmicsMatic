"""Qualify count/percent conversion using observed M/Cov, with source and packaged admission controls."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","rdata","official","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    a=parser.parse_args()
    out=a.out.resolve()
    out.mkdir()
    assert hashlib.sha256(a.rdata.read_bytes()).hexdigest()=="d29cec5951c53c908ee3c3b96264fa509c22583b7e959091447fe37dd6634d4d"
    source=out/"input"
    subprocess.run(["Rscript","--vanilla",Path(__file__).with_name("native_scales.R"),a.rdata,source],check=True)
    jar=a.jar.resolve()
    def native(op,args,tag,code):
        d=out/tag
        p=subprocess.run(["java","-jar",jar,"metilene",op,*map(str,args),"--out",d],capture_output=True,text=True)
        assert p.returncode==code,(tag,p.stderr)
        if code:
            assert (d/"WARNINGS.md").is_file() and not (d/"matrix.tsv").exists()
        return d
    def rows(f):
        with f.open() as reader:return list(csv.reader(reader,delimiter="\t"))
    actual=rows(source/"source-rates.tsv")
    record={"status":"PASS","jar_sha256":hashlib.sha256(jar.read_bytes()).hexdigest(),"observed_sites":len(actual)-1,"profiles":{}}
    flags=["--group-a","tumor","--group-b","normal"]
    for scale in ("percent","counts"):
        d=native("prepare",["--samples",source/(scale+".tsv"),"--scale",scale,*flags],scale,0)
        got=rows(d/"matrix.tsv")
        assert len(got)==len(actual) and got[0]==["chrom","pos"]+["tumor"]*3+["normal"]*3
        delta=0.0
        missing=0
        cells=0
        for expected,produced in zip(actual[1:],got[1:]):
            assert expected[:2]==produced[:2] and len(produced)==8
            for x,y in zip(expected[2:],produced[2:]):
                if x=="NA":
                    assert y=="NA";missing+=1
                else:
                    delta=max(delta,abs(float(x)-float(y)));cells+=1
        assert delta<8e-15 and missing>0
        if scale=="counts":assert "Zero-depth" in (d/"WARNINGS.md").read_text()
        record["profiles"][scale]={"finite_rates":cells,"matching_NA":missing,"maximum_absolute_difference":delta}
    # The original Perl sed also rewrites a chromosome name containing lowercase 'end'.
    demo=out/"control";demo.mkdir()
    for name in ("a","b"):(demo/(name+".bedGraph")).write_text("chr1end\t0\t1\t0.4\n")
    design=demo/"manifest.tsv"
    design.write_text("sample\tgroup\tbedgraph\na\tg1\ta.bedGraph\nb\tg2\tb.bedGraph\n")
    original=demo/"original.tsv"
    subprocess.run(["perl",a.official/"metilene_input.pl","--in1",demo/"a.bedGraph","--in2",demo/"b.bedGraph","-b",shutil.which("bedtools"),"--out",original],check=True,capture_output=True)
    assert rows(original)[1][0]=="chr1pos"
    alias=native("prepare",["--scale","fraction","--samples",design],"rename-contig",2)
    assert "alias" in (alias/"WARNINGS.md").read_text()
    (demo/"a.bedGraph").write_text("chr1\t0\t3\t0.4\nchr1\t2\t4\t0.5\n")
    (demo/"b.bedGraph").write_text("chr1\t0\t1\t0.4\n")
    overlap=native("prepare",["--scale","fraction","--samples",design],"overlap",2)
    assert "overlap" in (overlap/"WARNINGS.md").read_text()
    (demo/"a.bedGraph").unlink()
    missing=native("prepare",["--scale","fraction","--samples",design],"absent",3)
    assert "SKIP3" in (missing/"WARNINGS.md").read_text()
    record["diagnostics"]={"original_rewrites_contig":{"from":"chr1end","to":"chr1pos"},"native_ambiguous_contig":2,"overlapping_intervals":2,"absent_track":3,"partial_products":0}
    (out/"NATIVE-SCALES.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
