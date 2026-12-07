"""Check all public model rows; match them by exact marker and unordered alleles to chr22."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import subprocess


def prepare(refs, work):
    vcf, = refs.glob("ALL.chr22*.vcf.gz")
    vpath = work / "chr22.all.variants.tsv"
    if not vpath.exists():
        with vpath.open("w") as output:
            subprocess.run(["bcftools","query","-f","%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n",str(vcf)], stdout=output, check=True)
    variants = {}
    multiplicity = Counter()
    with vpath.open() as src:
        for line in src:
            chrom, pos, key, ref, alt = line.rstrip().split("\t")
            multiplicity[key] += 1
            if "," not in alt and key != "." and ";" not in key and alt != "*" and not alt.startswith("<"):
                variants[key] = (ref,alt)
    eligible = {k:v for k,v in variants.items() if multiplicity[k] == 1}
    union = set()
    inventory = []
    discordant = []
    modelsdir = work / "models"
    modelsdir.mkdir(exist_ok=True)
    for model in sorted((refs/"models").glob("*.dat")):
        population, trait = model.stem.split("_",1)
        counts = Counter()
        seen = set()
        matched = set()
        dest = modelsdir/model.name
        with model.open() as src, dest.open("w") as selected:
            header = src.readline().split()
            if header != ["snp","effect.allele","ref.allele","effect"]:
                raise ValueError(f"Unexpected columns in {model}")
            selected.write(" ".join(header) + "\n")
            for line in src:
                key, a1, a2, beta = line.split()
                counts["rows"] += 1
                counts["duplicate_id_rows"] += key in seen
                seen.add(key)
                counts["non_rs_id"] += not key.startswith("rs")
                finite = math.isfinite(float(beta))
                counts["nonfinite"] += not finite
                counts["identical_alleles"] += a1 == a2
                counts["zero"] += float(beta)==0
                if key not in eligible:
                    continue
                alleles = eligible[key]
                union.add(key)
                if (a1,a2) == alleles:
                    counts["effect_ref"] += 1
                elif (a2,a1) == alleles:
                    counts["effect_alt"] += 1
                else:
                    counts["unmatched_allele_pair"] += 1
                    counts["discordant_effect_compatible"] += a1 in alleles
                    discordant.append(dict(model=model.stem, id=key, effect_allele=a1, second=a2,
                                           vcf_ref=alleles[0], vcf_alt=alleles[1], effect_compatible=a1 in alleles))
                    continue
                if key in matched or not finite or a1 == a2:
                    raise ValueError(f"Invalid matched chr22 model row: {model.name}: {key}")
                matched.add(key)
                selected.write(line)
        union.update(matched)
        inventory.append(dict(model=model.stem, population=population, trait=trait, **counts,
                              selected_chr22=len(matched), source_sha256=hashlib.file_digest(model.open("rb"),"sha256").hexdigest()))
    if len(inventory) != 51 or len(union)==0:
        raise ValueError("Incomplete model intersection")
    (work/"included-ids.txt").write_text("\n".join(sorted(union))+"\n")
    with (work/"models.tsv").open("w") as f:
        f.write("model\tfile\n")
        for m in inventory:
            f.write(m["model"]+"\tmodels/"+m["model"]+".dat\n")
    with (work/"full-models.tsv").open("w") as f:
        f.write("model\tfile\n")
        for m in inventory:
            f.write(m["model"]+"\t"+str((refs/"models"/(m["model"]+".dat")).resolve())+"\n")
    return dict(chromosome=22, discordant=discordant, original_vcf_rows=sum(multiplicity.values()),
                unique_biallelic_ids=len(eligible), selected_union=len(union), inventory=inventory)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.work.mkdir(parents=True,exist_ok=True)
    result=prepare(a.refs,a.work)
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    vcf,=a.refs.glob("ALL.chr22*.vcf.gz")
    subprocess.run(["plink2","--vcf",str(vcf),"--double-id","--max-alleles","2","--extract",
                    str(a.work/"included-ids.txt"),"--make-bed","--threads","2","--memory","2048",
                    "--out",str(a.work/"phase3")], check=True)

if __name__=="__main__":
    main()
