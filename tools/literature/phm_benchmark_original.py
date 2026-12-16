"""Compare PHM preparation with the authors' getRsq, getLDSC.sh and collect.sh."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path
from scipy.stats import norm


def table(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def checked(cmd, cwd, env=None, stdin=None):
    p=subprocess.run([str(x) for x in cmd],cwd=cwd,env=env,input=stdin,capture_output=True)
    if p.returncode:
        raise RuntimeError(f"{Path(cmd[0]).name} exited {p.returncode}: " + p.stderr.decode(errors="replace")[-2000:])
    return p.stdout


def write_table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def run(args):
    s=args.inputs.resolve();d=args.design.resolve();out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    panel=table(d/"dosages.tsv.gz")
    picked={int(r["pos"]):r["variant"] for r in panel}
    src=s/"published.vcf.gz"
    header=checked(["bcftools","view","-h","-S",d/"samples.txt",src],out).decode()
    header=header.replace("##contig=<ID=chr22,","##contig=<ID=22,")
    body=checked(["bcftools","view","-H","-S",d/"samples.txt",src],out).decode().splitlines()
    lines=[]
    expected_calls=[]
    for line in body:
        chrom,pos,vid,ref,alt,tail = line.split("\t",5)
        name=vid if vid!="." else f"22:{pos}:{ref}:{alt}"
        if picked.get(int(pos)) != name:
            continue
        qual, filt, _, fmt, *samples = tail.split("\t")
        gt = fmt.split(":").index("GT")
        calls = [sample.split(":")[gt] for sample in samples]
        expected_calls.append("\t".join(["22", pos, vid, ref, alt, *calls]))
        lines.append("\t".join(["22", pos, vid, ref, alt, qual, filt, ".", "GT", *calls]))
    assert len(lines)==len(panel)
    vcf=out/"chr22.maf0.001.vcf.gz"
    checked(["bcftools","view","-Oz","-o",vcf,"-"],out,stdin=(header+"\n".join(lines)+"\n").encode())
    checked(["bcftools","index","-t",vcf],out)
    # getRsq passes the index filename to tbx_index_load. HTSlib 1.20 can
    # consequently look for an additional .tbi suffix. Both indexes are identical.
    index = Path(str(vcf) + ".tbi")
    shutil.copyfile(index, str(index) + ".tbi")
    observed_calls = checked(["bcftools", "query", "-f", "%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT[\\t%GT]\\n", vcf],out)
    expected_calls = ("\n".join(expected_calls) + "\n").encode()
    assert observed_calls == expected_calls
    selected_samples = (d/"samples.txt").read_text().splitlines()
    assert checked(["bcftools","query","-l",vcf],out).decode().splitlines() == selected_samples
    effects=table(args.gwas)
    with (out/"gwas.tsv").open("w") as f:
        for r in effects:
            b,p=float(r["beta"]),float(r["p"]);se=abs(b/norm.ppf(p/2))
            f.write("\t".join([r["chrom"],r["pos"],r["pos"],r["other_allele"],r["effect_allele"],str(b),str(se)])+"\n")
    checked(["bgzip","gwas.tsv"],out);checked(["tabix","-s","1","-b","2","-e","3","gwas.tsv.gz"],out)
    expression=table(d/"independent-features.tsv")
    positions={r["feature"]:r for r in table(d/"tss-input.tsv")}
    with gzip.open(out/"tss_cell_type_exp.txt.gz","wt") as f:
        for r in expression:
            loc=positions[r["feature"]]
            f.write("\t".join(["22",loc["tss"]]+[r[k] for k in r if k!="feature"])+"\n")
    env=dict(os.environ,PATH=str(args.getrsq.resolve().parent)+":"+os.environ["PATH"],LC_ALL="C")
    if args.hts_library:
        env["LD_LIBRARY_PATH"] = os.pathsep.join(filter(None, [str(args.hts_library.resolve()), env.get("LD_LIBRARY_PATH")]))
    # Use the released script unchanged via its own VCF directory option.
    checked(["bash",s/"getLDSC.sh","Boer","--vcffilesdir","./","--jobindex","1","--ngene","10000","--windowsize",args.window,"--gwas","gwas.tsv.gz"],out,env)
    checked(["bash",s/"collect.sh","res1.gz","--ngene","10000","--without-mhc"],out,env)
    java_ld=table(args.ld/"ld.tsv")
    by_ld={(r["feature"],int(r["pos"]),r["variant"]):float(r["ld_score"]) for r in java_ld}
    source_ld={}
    for row in expression:
        gene=row["feature"];t=int(positions[gene]["tss"])
        data=checked([args.getrsq,vcf,f"22:{max(1,t-args.window)}-{t+args.window}"],out,env)
        for line in data.decode().splitlines():
            chrom,pos,vid,ref,alt,value=line.split("\t")
            source_ld[gene,int(pos),vid if vid!="." else f"22:{pos}:{ref}:{alt}"]=float(value)
    assert set(source_ld)==set(by_ld)
    ld_error=max(abs(source_ld[k]-by_ld[k]) for k in source_ld)
    with gzip.open(out/"res1.gz","rt") as f: raw=[x.rstrip().split("\t") for x in f if x.strip()]
    with gzip.open(out/"input.gz","rt") as f: source=[x.rstrip().split("\t") for x in f if x.strip()]
    assert len(raw)==len(source)>0
    original={}
    for a,b in zip(raw,source):
        assert a[1]==b[0]
        key=(expression[int(b[0])-1]["feature"],int(a[3]),a[8])
        assert key not in original,key
        original[key]=(float(b[1]),float(b[2]))
    ours={(r["feature"],int(r["pos"]),r["reference_variant"]):(float(r["log_bf"]),float(r["log_prior"])) for r in table(args.associations/"associations.tsv")}
    assert original.keys()==ours.keys(),(len(original),len(ours))
    bf_error=max(abs(original[k][0]-ours[k][0]) for k in ours)
    prior_error=max(abs(original[k][1]-ours[k][1]) for k in ours)
    assert ld_error<0.00000051 and bf_error<0.0001 and prior_error<0.00011,(ld_error,bf_error,prior_error)
    jexp=table(args.expression/"features.tsv")
    assert [r["feature"] for r in jexp]==[r["feature"] for r in expression]
    xerr=max(abs(float(a[k])-float(b[k])) for a,b in zip(jexp,expression) for k in a if k!="feature")
    assert xerr<1e-12
    write_table(out/"ld-comparison.tsv", ["feature","pos","variant","stock_ld","project_ld"],
                ((*key, source_ld[key], by_ld[key]) for key in sorted(source_ld)))
    write_table(out/"association-comparison.tsv",
                ["feature","pos","variant","stock_log_bf","project_log_bf","stock_log_prior","project_log_prior"],
                ((*key, original[key][0], ours[key][0], original[key][1], ours[key][1]) for key in sorted(original)))
    write_table(out/"expression-comparison.tsv", ["feature","column","independent","project"],
                ((stock["feature"], key, stock[key], project[key]) for stock,project in zip(expression,jexp)
                 for key in stock if key != "feature"))
    result=dict(reference_rows=len(panel),gene_ld_rows=len(by_ld),max_ld_abs_error=ld_error,joined_rows=len(ours),
                max_log_bf_abs_error=bf_error,max_log_prior_abs_error=prior_error,expression_fields=len(expression)*(len(jexp[0])-1),
                max_expression_abs_error=xerr,window_each_side_bp=args.window)
    result.update(reference_samples=len(selected_samples), phased_gt_cells=len(panel)*len(selected_samples),
                  normalized_variant_and_gt_sha256=hashlib.sha256(observed_calls).hexdigest(),
                  index_names_identical=index.read_bytes()==Path(str(index)+".tbi").read_bytes(),
                  features=len(expression), exact_log_bfs=sum(original[k][0]==ours[k][0] for k in ours),
                  exact_log_priors=sum(original[k][1]==ours[k][1] for k in ours),
                  public_script_sha256={name:hashlib.sha256((s/name).read_bytes()).hexdigest()
                                        for name in ("getLDSC.sh","collect.sh")})
    if args.require_exact_associations and (bf_error != 0 or prior_error != 0):
        raise AssertionError(f"Expected exact stock association statistics: {bf_error=}, {prior_error=}")
    (out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ["inputs","design","gwas","getrsq","expression","ld","associations","output"]:p.add_argument("--"+opt,type=Path,required=True)
    p.add_argument("--window",type=int,default=50000)
    p.add_argument("--hts-library",type=Path,help="Library directory for the original getRsq HTSlib, e.g. the image's 1.20")
    p.add_argument("--require-exact-associations",action="store_true",
                   help="Reject any difference from printed stock log Bayes factors or log prior offsets.")
    run(p.parse_args())
