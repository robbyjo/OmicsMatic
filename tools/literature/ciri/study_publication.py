"""Read published P183 Figure S3, supplementary tables and saved source settings without individual RNA data."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET
from zipfile import ZipFile

COHORTS = ["MSBB","ROSMAP","HBCC","CMC","BrainGVEx"]
# Numbers transcribed left to right from the 29 S3D bars, with dot membership independently read from pixels.
COUNTS=[5236,4753,4386,4019,1420,1303,1127,423,396,376,212,128,122,112,45,43,38,28,20,17,14,9,5,4,2,2,1,1,1]


def table(workbook,index):
    with ZipFile(workbook) as z:
        ss=["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet=ET.fromstring(z.read(f"xl/worksheets/sheet{index+1}.xml"))
    rows=[]
    for row in sheet.findall(".//{*}row"):
        vals={}
        for c in row.findall("{*}c"):
            if (v:=c.findtext("{*}v")) is not None:
                vals["".join(i for i in c.get("r") if i.isalpha())]=ss[int(v)] if c.get("t")=="s" else v
        rows.append(vals)
    return [{h:r.get(col,"") for col,h in rows[1].items()} for r in rows[2:]]


def digitize(image):
    from PIL import Image
    im=Image.open(image).convert("RGB")
    assert im.size==(4929,4150),im.size
    rows=[]
    for i,n in enumerate(COUNTS):
        x=round(3159+i*(4797-3159)/28)
        # Off-centre pixels distinguish filled dark/blue dots from thin connectors and light grey dots.
        pattern=[int(sum(im.getpixel((x+12,y)))<3*175) for y in (3555,3654,3754,3854,3953)]
        assert sum(pattern)>0
        rows.append([*pattern,n])
    assert len({tuple(r[:-1]) for r in rows})==29
    return rows


def r_source_table(lines,heading,header):
    s=lines.split(heading,1)[1].split(header+"\n",1)[1].split("\n')",1)[0]
    return list(csv.DictReader([header,*s.splitlines()],delimiter="\t"))


def study(stage):
    w=stage/"analysis"
    r=(stage/"refs/brain.R").read_text()
    with ZipFile(stage/"refs/source.zip") as archive:
        source=lambda name:archive.read(next(n for n in archive.namelist() if n.endswith("/"+name))).decode("latin1")
        pe=source("circRNA_id_quantification.pl")
        se=source("circRNA_id_quantification_SE.pl")
        filt=source("ciri2bed.pl")
        assert "CIRI_v2.0.6/CIRI2.pl" in pe and "CIRI_v2.0.6/CIRI2.pl" in se
        assert "CIRIquant -t 4" in pe and "CIRIquant -t" not in se
        assert "$junction_reads>=2 and $junction_reads_ratio >=0.05" in filt
        assert 'join("\\t",$chr,$circRNA_start' in filt
        assert "bwa mem -t 4  -T 19 $genome_file" in pe
    article=" ".join("".join(ET.parse(stage/"refs/article.xml").getroot().itertext()).split())
    for term in ("355,415","24,243","18,241","23,548","1,312 circRNAs","2,865","2,443","101,203"):
        assert term in article
    raw=r_source_table(r,"### Figure S3a","cohort\ttype\tnum")
    sets={item["cohort"].split("/")[0]:int(item["num"]) for item in raw if item["type"]=="filtered circRNAs"}
    unconditional={item["cohort"].split("/")[0]:int(item["num"]) for item in raw if item["type"]=="all circRNAs"}
    classes=r_source_table(r,"### Figure S3b","cohort\texonic\tintergenic\tintronic\tother")
    for a in classes:
        assert sum(int(a[k]) for k in ("exonic","intergenic","intronic","other"))==sets[a["cohort"].split("/")[0]]
    fractions={x["cohort"].split("/")[0]:float(x["num"]) for x in r_source_table(r,"### Figure S3c","cohort\tnum")}
    s4=r_source_table(r,"### Figure S4a","cohort\ttype\tnum")
    tested={item["cohort"]:int(item["num"]) for item in s4 if item["type"]=="tested circRNAs"}
    associated={item["cohort"]:int(item["num"]) for item in s4 if item["type"].startswith("eCircRNA")}
    assert tested["meta"]==23548 and associated["meta"]==1312
    rows=digitize(w/"s3-000.png")
    with (w/"S3D-intersections.tsv").open("w",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows([[*COHORTS,"count"],*rows])
    margins={c:sum(r[j]*r[-1] for r in rows) for j,c in enumerate(COHORTS)}
    assert margins=={c:sets[c] for c in COHORTS},margins
    union=sum(row[-1] for row in rows)
    multi=sum(row[-1] for row in rows if sum(row[:-1])>=2)
    four=sum(row[-1] for row in rows if any(row[1:5]))
    assert (union,multi,four)==(24243,18241,24215)
    s1=table(stage/"refs/mmc2.xlsx",1)
    s6=table(stage/"refs/mmc2.xlsx",6)
    significance=Counter()
    errors={"b_SMR":0.0,"se_SMR":0.0,"neg_log10_p_SMR":0.0}
    for v in s6:
        by=float(v["b_GWAS"]); bx=float(v["b_eQTL"]); sy=float(v["se_GWAS"]); sx=float(v["se_eQTL"])
        beta=by/bx
        se=math.hypot(sy/bx,beta*sx/bx)
        errors["b_SMR"]=max(errors["b_SMR"],abs(beta-float(v["b_SMR"])))
        errors["se_SMR"]=max(errors["se_SMR"],abs(se-float(v["se_SMR"])))
        p=math.erfc(abs(float(v["b_SMR"])/float(v["se_SMR"]))/math.sqrt(2))
        errors["neg_log10_p_SMR"]=max(errors["neg_log10_p_SMR"],abs(math.log10(p/float(v["p_SMR"]))))
        significance["p_heidi_gt_001"]+=float(v["p_HEIDI"])>0.01
        significance["p_eqtl_lt_5e_8"]+=float(v["p_eQTL"])<5e-8
    assert errors["b_SMR"]<2e-7 and errors["se_SMR"]<1e-7 and errors["neg_log10_p_SMR"]<3e-5
    return dict(status="PASS_PUBLISHED_COUNTS_AND_SUMMARIES",paper="P183",publication_doi="10.1016/j.ajhg.2025.11.012",
                code_commit="532bb9334753e4c753ca92c5d8afb34ec6215a97",s3a_all=unconditional,s3a_robust=sets,
                s3b_class_sums_match_all_seven_s3a_robust_totals=True,s3c_find_circ_confirmation=fractions,
                s3d=dict(exclusive_nonzero_groups=len(rows),five_cohort_union=union,in_at_least_two=multi,in_all_five=sum(r[-1] for r in rows if sum(r[:-1])==5),
                         five_marginals=margins,four_cohort_union_from_figure=four,reported_four_cohort_eqtl_input=23548,
                         four_union_minus_tested=four-23548,MSBB_only=union-four),
                s4=dict(tested=tested,associated=associated,robust_minus_tested={c:sets[c]-n for c,n in tested.items() if c!="meta"}),
                s1=dict(table_rows=len(s1),listed_samples_sum=sum(int(v["Sample size"]) for v in s1),post_qc_samples=2865,individuals=2443),
                s6=dict(trait_probe_rows=len(s6),unique_circRNA_probes=len({r["probeID"] for r in s6}),traits=len({r["trait_name"] for r in s6}),
                        maximum_absolute_difference=errors,threshold_counts=dict(significance),
                        scope="Ratios and delta-method standard errors reconstructed from rounded Table S6 inputs. P-values checked from released SMR estimates and standard errors. COLOC posteriors, raw genotypes, sample-level junctions and multiple-testing universe are not included in S6."),
                source_limit="The cohort matrix used to generate S3D is named by the figure script but absent from the repository. The graphic label says >20%; the caption says at least 20%. The 667 additional loci cannot be assigned to a particular filter from published marginals.")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--pdfimages",type=Path,required=True);a=p.parse_args()
    subprocess.run([str(a.pdfimages),"-f","7","-l","7","-png",str(a.stage/"refs/mmc1.pdf"),str(a.stage/"analysis/s3")],check=True)
    (a.stage/"STUDY-PUBLICATION.json").write_text(json.dumps(study(a.stage),indent=2)+"\n")
