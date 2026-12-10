# SPDX-License-Identifier: GPL-3.0-or-later
"""Run an authenticated, user-supplied MAJIQTL entry point on indexed local files."""
from contextlib import closing
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
COLUMNS = ("junction_id chrom gene_start gene_end strand cis_snps distance variant_id "
           "variant_chrom variant_start variant_end p_value beta lead se statistic_or_status").split()
SLOPES = ("0","0.25","0.5","0.75","1","1.5","2","2.5","3","3.5","4","4.5","5","7.5","10")
GENES = "gene chrom start end strand lead_p junction_id variant_id unweighted_p".split() + ["lambda_"+s for s in SLOPES]


class Unavailable(Exception):
    pass


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(1048576), b""):
            h.update(part)
    return h.hexdigest()


def verified_copy(src, dest, expected):
    if not src.is_file():
        raise Unavailable("Missing original component " + src.name)
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dest)
    if sha(dest) != expected:
        raise Unavailable("Original component checksum differs: " + src.name)


def prepare_source(cfg, weighted):
    root = Path(cfg["source"])
    copied = HERE/"source"
    lock = json.loads((HERE/"source-lock.json").read_text())
    for rel, digest in lock.items():
        if rel.endswith(".py"):
            verified_copy(root/rel, copied/rel, digest)
    base = copied/"src/sqtl"
    if weighted:
        rel = "src/sqtl/__pycache__/qtltools.cpython-39.pyc"
        verified_copy(root/rel, base/"qtltools.pyc", lock[rel])
        rel = "data/example/input/gp_weight_model.pkl"
        verified_copy(Path(cfg.get("model",str(root/rel))), HERE/"official.pkl", lock[rel])
    return base


def table_header(reader):
    if not reader.header:
        raise ValueError("BED needs a tabix-indexed header with six annotation fields and sample IDs")
    fields = reader.header[0].split("\t")
    if len(fields) < 7 or any(not s for s in fields[6:]) or len(set(fields[6:])) != len(fields[6:]):
        raise ValueError("BED sample columns must have unique nonempty identifiers")
    return fields[6:]


def validate_tables(cfg, weighted, notes):
    import pysam
    import cyvcf2
    with pysam.TabixFile(cfg["bed"]) as bed, closing(cyvcf2.VCF(cfg["vcf"],gts012=True)) as vcf:
        ph = table_header(bed)
        if len(set(vcf.samples)) != len(vcf.samples):
            raise ValueError("VCF contains duplicate sample names")
        common = sorted(set(ph).intersection(vcf.samples))
        cov_names = None
        cov_rows = 0
        if "covariates" in cfg:
            with open(cfg["covariates"], newline="") as f:
                reader = csv.reader(f,delimiter="\t")
                cov_names = next(reader)[1:]
                common = sorted(set(common).intersection(cov_names))
                for row in reader:
                    if len(row) != len(cov_names)+1 or any(not math.isfinite(float(x)) for x in row[1:]):
                        raise ValueError("Covariate table must have complete finite sample columns")
                    cov_rows += 1
            if cov_names != common:
                raise ValueError("Reorder covariate columns to the sorted matching samples; original loadData uses covariate rows by position")
        if len(common) <= 2+cov_rows:
            raise ValueError("Too few jointly matched observations for genotype, intercept and supplied covariates")
        before=len(vcf.samples)
        vcf.set_samples(common)
        if list(vcf.samples) != common:
            raise ValueError("Reorder the VCF samples to the sorted intersection used by the original BED reader")
        if len(common) != before or len(common) != len(ph):
            notes.append("The source uses the sorted intersection of sample IDs; additional samples were excluded.")
        chrom=cfg.get("chrom","all")
        if chrom != "all" and chrom not in bed.contigs:
            raise ValueError("Requested chromosome is absent from the BED index")
        if "total" in cfg:
            with pysam.TabixFile(cfg["total"]) as total:
                if table_header(total)!=ph:
                    raise ValueError("Match the count BED sample columns exactly between junction and total files")
                for a,b in itertools.zip_longest(bed.fetch(),total.fetch()):
                    if a is None or b is None or a.split("\t",6)[:6]!=b.split("\t",6)[:6]:
                        raise ValueError("Match the count BED feature order and six annotation fields; original zip reads paired rows by position")
        if cfg.get("mode")=="count" and "covariates" in cfg:
            notes.append("The original script residualizes junction counts before its beta-binomial call when covariates are supplied. Inspect nonfinite results and convergence.")
        return len(common)
def run():
    cfg=dict(line.split("\t",1) for line in (HERE/"args.tsv").read_text().splitlines())
    work=Path(cfg["work"])
    weighted=cfg["op"]=="sgene-original"
    base=prepare_source(cfg,weighted)
    try:
        import numpy
        import scipy
        import pandas
        import sklearn
        import pysam
        import cyvcf2
        import statsmodels.api
    except (ImportError,OSError) as exc:
        raise Unavailable("Missing compatible Python dependencies: " + str(exc)) from exc
    if weighted and (sys.version_info[:2]!=(3,9) or sklearn.__version__!="0.23.2"):
        raise Unavailable("The authors' bytecode and GP require CPython 3.9 and scikit-learn 0.23.2")
    notes=[]
    n=validate_tables(cfg,weighted,notes)
    threads=int(cfg["threads"])
    shards=work/"shards"
    shards.mkdir()
    extra={}
    if weighted:
        prefix=HERE/"association"
        for j in range(1,threads+1):
            path=Path(cfg["prefix"]+"."+str(j)+".tmp")
            if not path.is_file():
                raise ValueError("Missing original association shard: " + path.name + ". Match --threads to the previous PSI run")
            extra["association_shard_"+str(j)+"_sha256"]=sha(path)
            local=Path(str(prefix)+"."+str(j)+".tmp")
            try:
                os.link(path,local)
            except OSError:
                shutil.copyfile(path,local)
        script=base/"majiqtl_sgene.py"
        args=[cfg["vcf"],cfg["bed"],str(prefix),cfg["window"],cfg["threads"],str(HERE/"official.pkl")]
        if "seed" in cfg:
            if os.name!="posix":
                raise Unavailable("Fixed-seed sGene replay requires a POSIX fork environment")
            # The published worker draws from NumPy's inherited global stream; fixed-clock or code patches are unnecessary.
            command=[sys.executable,"-c",
                     "import sys,runpy,numpy as np;from pathlib import Path;"
                     "s=sys.argv.pop(1);sys.argv=sys.argv[1:];sys.path.insert(0,str(Path(sys.argv[0]).parent));"
                     "np.random.seed(int(s));runpy.run_path(sys.argv[0],run_name='__main__')",
                     cfg["seed"],str(script),*args]
        else:
            command=[sys.executable,str(script),*args]
        header=GENES
    else:
        script=base/"majiqtl_sqtl.py"
        command=[sys.executable,str(script),"--vcf",cfg["vcf"],"--bed",cfg["bed"]]
        if "total" in cfg:
            command.append(cfg["total"])
        command.extend(["--mode",cfg["mode"],"--window",cfg["window"],"--window_pos",cfg["position"],
                        "--chrom",cfg["chrom"],"-J",cfg["threads"],"--out",str(shards/"association")])
        if "covariates" in cfg:
            command.extend(["--cov",cfg["covariates"]])
        header=COLUMNS
    subprocess.run(command,check=True)
    num=nonfinite=nonconverged=0
    with (work/("genes.tsv" if weighted else "associations.tsv")).open("w",newline="") as out:
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        for j in range(1,threads+1):
            if weighted:
                shard=shards/f"gene.{j}.sgene.tmp"
                (HERE/f"association.{j}.sgene.tmp").rename(shard)
            else:
                shard=shards/f"association.{j}.tmp"
            with shard.open() as f:
                for line in f:
                    row=line.split()
                    if len(row)!=len(header):
                        raise ValueError(f"Unexpected original output width in {shard.name}: {len(row)} fields")
                    values = row[8:] if weighted else [row[11],row[12],row[14],row[15]]
                    if any(not math.isfinite(float(v)) for v in values):
                        nonfinite+=1
                    if not weighted and cfg["mode"]=="count" and float(row[15])!=1:
                        nonconverged+=1
                    writer.writerow(row)
                    num+=1
    if num==0:
        notes.append("The original emitted zero rows. Check selected chromosome, cis-window overlap and upstream partitions.")
    if nonfinite or nonconverged:
        notes.append(f"Original output retains {nonfinite} rows with nonfinite statistics and {nonconverged} count rows with a fit status other than 1.")
    if weighted:
        notes.append("The released sGene worker uses 1,000 simulated draws; zero empirical p-values are possible. Each original shard processes its final line before adding that line's association.")
    data={"source_commit":"624e75ac6f8a7796b4891bca5e79ae95709314c0","python":sys.version.split()[0],
          "numpy":numpy.__version__,"scipy":scipy.__version__,"pandas":pandas.__version__,
          "scikit-learn":sklearn.__version__,"pysam":pysam.__version__,"cyvcf2":cyvcf2.__version__,
          "statsmodels":statsmodels.__version__,"matched_samples":n,"mode":cfg.get("mode","sgene"),
          "window_bp":cfg["window"],"window_pos":cfg.get("position","gene"),
          "chrom":cfg.get("chrom","all"),"workers":threads,"numpy_seed":cfg.get("seed","upstream-default"),
          "rows":num,"nonfinite_rows":nonfinite,"count_nonconverged":nonconverged,**extra}
    with (work/"settings.tsv").open("w",newline="") as out:
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow(["key","value"]);writer.writerows(data.items())
    if notes:
        (work/"source-warnings.txt").write_text("\n".join(notes)+"\n")


if __name__=="__main__":
    try:
        run()
    except Unavailable as e:
        print("MAJIQTL "+str(e),file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, StopIteration, subprocess.SubprocessError) as e:
        print("MAJIQTL "+str(e),file=sys.stderr)
        sys.exit(2)
