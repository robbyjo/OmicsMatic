"""Run PLINK's signed dosage correlations and the unaltered P104 Perl matrix converter on the GEUVADIS cohort."""
import argparse,csv,gzip,hashlib,io,json,os,subprocess,tarfile,urllib.request
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ("work","expression-archive","plink"):p.add_argument("--"+n,required=True,type=Path)
p.add_argument("--jar",type=Path);p.add_argument("--jar-sha256");a=p.parse_args()
w=a.work.resolve();d=w/"plink";d.mkdir(exist_ok=True,parents=True)
def tab(f):
    with f.open() as i:return list(csv.DictReader(i,delimiter="\t"))
def sha(f):
    with f.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()
with tarfile.open(a.expression_archive,"r:gz") as arc:
    samples=[r["sample_id"] for r in csv.DictReader(io.TextIOWrapper(arc.extractfile("expression/samples.tsv")),delimiter="\t")]
variants=tab(w/"inputs/z.tsv");axis={r["rsid"]:r for r in variants};assert len(variants)==70 and len(set(samples))==445
source_url="https://raw.githubusercontent.com/DiseaseNeuroGenomics/nps_ad/71323f6bb1354888f4998bbd72b515d8253bd5f8/analysis/freeze2/eQTL/finemap/convert_plink_R_to_matrix_for_finemap.pl"
converter=d/"source-convert.pl"
if not converter.exists():converter.write_bytes(urllib.request.urlopen(source_url,timeout=35).read())
assert sha(converter)=="8be99ddb1385a0281a85aa71b70e6a983d812795f94e36994dd90ae1c1520c14"
with gzip.open(w/"LDLR.b37.1kg.vcf.gz","rt") as source,(d/"geuvadis.vcf").open("w") as out:
    emitted=set()
    for line in source:
        if line.startswith("##"):out.write(line);continue
        r=line.rstrip("\n").split("\t")
        if r[0]=="#CHROM":
            v_samples=r[9:];order=[v_samples.index(k) for k in samples];out.write("\t".join(r[:9]+samples)+"\n");continue
        id=":".join([r[0],r[1],r[3],r[4]])
        if id not in axis:continue
        emitted.add(id);r[2]=id;out.write("\t".join(r[:9]+[r[9+i] for i in order])+"\n")
    assert emitted==set(axis)
(d/"effect-alleles").write_text("".join(r["rsid"]+"\t"+r["allele1"]+"\n" for r in variants))
def run(cmd,out):
    with out.open("wb") as f:subprocess.run(cmd,cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
run([str(a.plink.resolve()),"--vcf","geuvadis.vcf","--double-id","--allow-no-sex","--a1-allele","effect-alleles","2","1","--make-bed","--out","dosage"],d/"plink-conversion.log")
bim=[l.split() for l in (d/"dosage.bim").read_text().splitlines()]
assert len(bim)==len(axis) and all(x[4]==axis[x[1]]["allele1"] and x[5]==axis[x[1]]["allele2"] for x in bim)
run([str(a.plink.resolve()),"--bfile","dosage","--r","--ld-window-r2","0","--ld-window-kb","5000","--ld-window","99999","--out","pairs"],d/"plink-pairs.log")
with (d/"original-labelled.tsv").open("wb") as out:subprocess.run(["perl",str(converter),str(d/"pairs.ld")],check=True,stdout=out)
orig=(d/"original-labelled.tsv").read_text().splitlines();order=orig[0].split()
assert len(order)==70 and order==[r["rsid"] for r in sorted(variants,key=lambda t:int(t["position"]))] and len(orig)==71
pairs=(d/"pairs.ld").read_text().splitlines();assert len(pairs)==2416 and pairs[0].split()[-1]=="R"
assert len((d/"dosage.fam").read_text().splitlines())==445
z={r["rsid"]:r["z"] for r in variants}
expected_z="".join(i+"\t"+z[i]+"\n" for i in order);(d/"original.z").write_text(expected_z)
expected_ld="".join("\t".join(x.split()[1:])+"\n" for x in orig[1:]);(d/"original.ld").write_text(expected_ld)
rec=dict(status="PASS",plink_version=subprocess.check_output([str(a.plink),"--version"],text=True).strip(),plink_sha256=sha(a.plink),
         converter_url=source_url,converter_sha256=sha(converter),samples=445,variants=70,original_signed_pairs=2415,all_effect_alleles_pinned_ALT=True,
         definition="PLINK signed correlations of observed ALT dosages on the 445 assay participants, using the P104 LD window settings. The separately validated regression-matched assay locus uses covariate-residualized LD.")
if a.jar:
    assert a.jar_sha256==sha(a.jar);jar=a.jar.resolve();dest=d/("package-"+a.jar_sha256[:10])
    if not dest.exists():
        run(["java","-jar",str(jar),"caviar","prepare-ld","--z",str(w/"inputs/locus.z"),"--ld-pairs",str(d/"pairs.ld"),"--out",str(dest)],d/"package.log")
    assert (dest/"source-labelled.tsv").read_bytes()==(d/"original-labelled.tsv").read_bytes()
    assert (dest/"locus.ld").read_bytes()==(d/"original.ld").read_bytes()
    assert (dest/"locus.z").read_bytes()==(d/"original.z").read_bytes()
    assert (dest/"ld-variants.tsv").read_text().splitlines()==["rsid"]+order
    keyed=(dest/"keyed-ld.tsv").read_text().splitlines();assert keyed[0].split()==["rsid"]+order and [q.split() for q in keyed[1:]]==[q.split() for q in orig[1:]]
    rec.update(jar_sha256=a.jar_sha256,exact_original_labelled_bytes=True,exact_original_numeric_bytes=True,exact_source_Z_lookup_bytes=True,
               matched_matrix_cells=4900,allele_matched_axis_ids=70,checked_keyed_values=4900)
(w/"ADAPTER-PREPARE-LD.json").write_text(json.dumps(rec,indent=2)+"\n");print(rec)
