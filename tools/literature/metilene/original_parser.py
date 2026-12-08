"""Test released parser anomalies with measured CpGs, and verify the JAR's response."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from original_compare import run_jar
from original_direct import sha

def main():
    root,jar,exe=map(Path,sys.argv[1:4]);digest=sys.argv[4];assert sha(jar)==digest
    work=root/("input-guard-checks-"+digest[:12]);work.mkdir()
    source=(root/"human/small.tsv").read_text().splitlines()
    diagnostics={}
    flags=["--group-a","tumor","--group-b","normal","--executable",str(exe)]
    for name,token in [("blank",""),("NA","NA"),("exponent","1e-2")]:
        lines=source[:4];fields=lines[1].split("\t");fields[2]=token;lines[1]="\t".join(fields)
        mat=work/(name+".tsv");mat.write_text("\n".join(lines)+"\n")
        args=[str(exe),"-a","tumor","-b","normal","-f","3","-d","0",str(mat)]
        direct=subprocess.run(args,capture_output=True,check=True,timeout=30).stdout
        (work/(name+".raw.tsv")).write_bytes(direct)
        dest=work/name;code=2 if name=="blank" else 0
        message=run_jar(jar,"original-cpg",[*flags,"--matrix",mat,"--min-diff","0"],dest,code)
        if name=="blank":
            assert "Replace blank cells with NA" in message and not (dest/"results.tsv").exists()
        else:
            assert direct==(dest/"original.tsv").read_bytes()
            if name=="exponent":assert "scientific-notation" in message+(dest/"WARNINGS.md").read_text()
        diagnostics[name]={"direct_rows":len(direct.splitlines()),"packaged_status":code,
                           "scientific_table_published":(dest/"results.tsv").exists()}
    assert (work/"NA.raw.tsv").read_bytes()==(work/"exponent.raw.tsv").read_bytes()
    legacy=root/"invalid-coordinate-control"
    beds={}
    # Recreate R's original floating-point BED serialization from each corrected integer input.
    rcode="a<-commandArgs(TRUE);x<-read.delim(a[1],header=FALSE);x[,2]<-as.double(x[,2]);x[,3]<-as.double(x[,3]);write.table(x,a[2],sep='\\t',quote=FALSE,col.names=FALSE,row.names=FALSE)"
    for panel in ("complete","missing"):
        good=root/"human"/(panel+".bed");bad=work/(panel+".bad.bed")
        subprocess.run(["Rscript","--vanilla","-e",rcode,str(good),str(bad)],check=True)
        if legacy.exists():assert sha(bad)==sha(legacy/(panel+".bed"))
        dest=work/(panel+"-malformed")
        run_jar(jar,"original-regions",[*flags,"--matrix",root/"human"/(panel+".tsv"),"--regions",bad],dest,2)
        assert not (dest/"results.tsv").exists()
        rows=sum(any("e" in s.lower() for s in line.split("\t")[1:3]) for line in bad.read_text().splitlines())
        case="regions-default" if panel=="complete" else "missing-regions"
        beds[panel]={"original_noninteger_bed_rows":rows,"malformed_bed_sha256":sha(bad),"integer_bed_sha256":sha(good),
                     "corrected_original_output_sha256":sha(root/"direct"/(case+".tsv")),"packaged_status":2}
        if legacy.exists():
            badout=legacy/"direct"/(case+".tsv");beds[panel]["invalidated_original_output_sha256"]=sha(badout)
            with badout.open() as f:values=list(csv.reader(f,delimiter="\t"))
            beds[panel]["invalidated_rows_with_coordinate_one"]=sum(x[1]=="1" or x[2]=="1" for x in values)
    for label,intervals,absent in [
        ("mixed-contigs",["chr20\t0\t100","chr22\t16050700\t16300000","chr23\t0\t100"],True),
        ("represented-empty-window",["chr22\t1\t4","chr22\t16050700\t16300000"],False)]:
        bed=work/(label+".bed");bed.write_text("\n".join(intervals)+"\n")
        argv=[str(exe),"-a","tumor","-b","normal","-d","0","-f","2","-B",str(bed),str(root/"human/small.tsv")]
        upstream=subprocess.run(argv,capture_output=True,check=True,timeout=30)
        dest=work/label
        msg=run_jar(jar,"original-regions",[*flags,"--matrix",root/"human/small.tsv","--min-diff","0","--regions",bed],dest)
        assert (dest/"original.tsv").read_bytes()==upstream.stdout
        eligibility=(dest/"region-eligibility.tsv").read_text().splitlines();assert len(eligibility)==3 and "unreportable" in eligibility[1] and "eligible" in eligibility[2]
        assert len((dest/"results.tsv").read_text().splitlines())==2
        if absent:assert "2 BED intervals span 2 contigs absent" in msg+(dest/"WARNINGS.md").read_text()
        diagnostics[label]={"packaged_status":0,"direct_and_packaged_raw_match":True,"direct_rows":len(upstream.stdout.splitlines()),"eligible_rows":1,"unreportable_rows":1,
                            "source_test_count_line":upstream.stderr.decode().split("Number of Tests:")[-1].strip()}
    galaxy=root/"galaxy"
    def table(p):return {tuple(r[:3]):r for r in (line.split("\t") for line in p.read_text().splitlines())}
    x=table(galaxy/"prepared/authors-bonferroni.tsv");y=table(galaxy/"old/metilene.out")
    same=sum(all(float(format(float(row[i]),".2g"))==float(y[k][i]) if i in (3,6,7)
                 else float(row[i])==float(y[k][i]) for i in range(3,10)) for k,row in x.items())
    assert len(x)==len(y)==same==102
    (root/"ORIGINAL-PARSER.json").write_text(json.dumps({"status":"PASS","jar_sha256":digest,"matrix_tokens":diagnostics,
            "real_coordinate_controls":beds,"historical_galaxy_rows_matching_at_published_precision":same,
            "older_probability_format":"Two significant digits for q, MWU and KS. Compare the remaining numeric fields without rounding."},indent=2)+"\n")
    print("7 parser profiles verified; 102 historical Galaxy rows agree at released precision")
if __name__=="__main__":main()
