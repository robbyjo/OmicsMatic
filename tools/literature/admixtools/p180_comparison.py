"""Compare published Armenian D-statistic worksheets and linked genotype sensitivity runs."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import hashlib
import math
from pathlib import Path
from statistics import correlation, median

from openpyxl import load_workbook


def summarize(refs):
    all_rows=[]
    tables={}
    for tab in (4,5,6,7,8,10,11,12,13,14):
        book=load_workbook(refs/f"P180-mmc{tab+1}.xlsx",read_only=True,data_only=True)
        try:
            for sheet in book:
                rows=list(sheet.rows)
                if [c.value for c in rows[1][:9]]!=["A","B","X","Y","D","Zscore","BABA","ABBA","SNPs"]:
                    raise ValueError("Unexpected original table layout: "+sheet.title)
                values=[];bold=0;styled=0
                for i,row in enumerate(rows[2:],3):
                    keys=[c.value for c in row[:9]]
                    if not any(v is not None for v in keys):continue
                    a,b,x,y,d,z,baba,abba,snps=keys
                    if not (all(isinstance(v,str) and v for v in (a,b,x,y)) and
                            all(isinstance(v,(float,int)) and math.isfinite(v) for v in (d,z,baba,abba,snps))):
                        raise ValueError(f"Invalid D fields S{tab} {sheet.title} {i}")
                    s=baba+abba
                    d_raw=(baba-abba)/s
                    # In upstream 7.0.1, sz[0:2] are nnint(zbaba,zabba).
                    # Each printed count has uncertainty of half a unit; extrema of the ratio over this rectangle occur at opposite corners.
                    tolerance=0.5e-4+1/s
                    vals=dict(key=(a,b,x,y),d=d,z=z,snps=snps,raw=d_raw,rounded=abs(d_raw-d)<=0.00005+1e-12,
                              compatible=abs(d_raw-d)<=tolerance+1e-12,sig=abs(z)>3,below_cutoff=snps<35000)
                    values.append(vals)
                    if tab!=4:
                        styled+=1
                        bold+=bool(row[5].font.bold)==vals["sig"]
                if not values:raise ValueError("Empty published D table")
                all_rows.extend(values)
                tables[f"S{tab}:{sheet.title}"]=dict(rows=len(values),significant=sum(r["sig"] for r in values),
                   distinct_quartets=len({r["key"] for r in values}),snp_min=min(r["snps"] for r in values),snp_max=max(r["snps"] for r in values),
                   below_paper_35000_snp_cutoff=sum(r["below_cutoff"] for r in values),compatible_with_printed_D=sum(r["compatible"] for r in values),
                   directly_rounds_to_printed_D=sum(r["rounded"] for r in values),maximum_absolute_D_difference=max(abs(r["raw"]-r["d"]) for r in values),
                   Z_cell_bold_agree_with_caption=bold,Z_styled_rows=styled)
        finally:book.close()
    result=dict(d_stat_workbooks=10,worksheets=len(tables),rows=len(all_rows),classified_as_significant=sum(r["sig"] for r in all_rows),
        below_paper_35000_snp_cutoff=sum(r["below_cutoff"] for r in all_rows),all_signs_D_match_Z_except_rounded_zero=sum(r["d"]!=0 and r["d"]*r["z"]<0 for r in all_rows)==0,
        exactly_rounds_from_integer_patterns=sum(r["rounded"] for r in all_rows),all_D_compatible_with_joint_print_precision=all(r["compatible"] for r in all_rows),
        source_formula="(BABA - ABBA)/(BABA + ABBA). The original prints integer-rounded pattern counts and four decimal places for D.",tables=tables)
    return result


def replays(refs,work):
    book=load_workbook(refs/"P180-mmc15.xlsx",read_only=True,data_only=True)
    try:
        paper=[r for r in list(book.active.values)[2:] if isinstance(r[4],(int,float))]
    finally:book.close()
    out={}
    for folder,marker_set in (("s14-prep","deposited-vcf"),("s14-aadr","aadr-transversions")):
        path=work/folder
        if not path.is_dir():raise ValueError("Missing completed original controls")
        direct=[s.split()[1:] for s in (path/"direct.out").read_text().splitlines() if s.startswith("result:")]
        packaged=[s.split()[1:] for s in (path/"release-packaged/report.txt").read_text().splitlines() if s.startswith("result:")]
        if direct!=packaged:raise ValueError("Direct and packaged original outputs differ")
        with (path/"release-packaged/results.tsv").open() as f:
            tsv=list(csv.reader(f,delimiter="\t"))
        if tsv[1:]!=direct:raise ValueError("Normalized table changed original report formatting")
        # The author workbook repeats some named quartets. Retain their sheet order and all published fields.
        prepared_keys=[tuple(s.split()) for s in (path/"quartets.txt").read_text().splitlines()]
        if prepared_keys!=[tuple(row[:4]) for row in direct]:raise ValueError("Changed quartet order")
        sizes=Counter(line.split()[2] for line in (path/"input.ind").read_text().splitlines())
        selected=[r for r in paper if all(g in sizes for g in r[:4]) and all(sizes[g]==n for g,n in zip(r[:3],r[9:12]))]
        if [tuple(r[:4]) for r in selected]!=prepared_keys:raise ValueError("Published row identities/group sizes differ")
        d=[];z=[];pd=[];pz=[];n=[];pn=[];counts=Counter()
        for fields,pub in zip(direct,selected):
            raw_d,sd,raw_z=float(fields[4]),float(fields[5]),float(fields[6]);ss=int(fields[9])
            d.append(raw_d);z.append(raw_z);pd.append(pub[4]);pz.append(pub[5]);n.append(ss);pn.append(pub[8])
            counts["D_at_published_precision"]+=raw_d==pub[4]
            counts["Z_at_published_precision"]+=raw_z==pub[5]
            counts["D_sign"]+=(raw_d>0)-(raw_d<0)==(pub[4]>0)-(pub[4]<0)
            counts["absolute_Z_over_3"]+=(abs(raw_z)>3)==(abs(pub[5])>3)
            counts["SNP_count"]+=ss==pub[8]
            counts["both_printed_pattern_counts"]+=int(fields[7])==pub[6] and int(fields[8])==pub[7]
        prep=json.loads((path/"preparation.json").read_bytes())
        if len(d)!=prep["named_quartets_with_all_published_group_sizes"]:raise ValueError("Missing quartet")
        out[marker_set]=dict(preparation=prep,direct_packaged_complete_scientific_records_equal=True,
            results_rows=len(d),distinct_quartets=len(set(prepared_keys)),fields_per_record=len(tsv[0]),source_allele_counts_labelled_BABA_ABBA=True,publisher_agreement=dict(counts),
            pearson_D=correlation(d,pd),pearson_Z=correlation(z,pz),median_absolute_D_difference=median(abs(x-y) for x,y in zip(d,pd)),
            median_absolute_Z_difference=median(abs(x-y) for x,y in zip(z,pz)),median_SNP_count_difference=median(x-y for x,y in zip(n,pn)),
            prepared_sha256={k:sha256((path/k).read_bytes()).hexdigest() for k in ("input.geno","input.ind","input.snp","quartets.txt")},
            normalized_result_sha256=sha256((path/"release-packaged/results.tsv").read_bytes()).hexdigest())
    return out


def figshare_sources(refs):
    source = json.loads((refs / "P180-figshare.json").read_bytes())
    records = []
    for entry in source["files"]:
        path = refs / entry["name"]
        md5, checksum = hashlib.md5(), hashlib.sha256()
        with path.open("rb") as f:
            for block in iter(lambda: f.read(1024 * 1024), b""):
                md5.update(block)
                checksum.update(block)
        if path.stat().st_size != entry["size"] or md5.hexdigest() != entry["computed_md5"]:
            raise ValueError("Figshare content differs from its versioned source: " + path.name)
        records.append(dict(file=path.name, source=entry["download_url"], bytes=entry["size"],
                            md5=md5.hexdigest(), sha256=checksum.hexdigest()))
    return dict(deposit=source["url_public_html"], objects=records)


def chip_reference(refs):
    book=load_workbook(refs/"P180-mmc2.xlsx",read_only=True,data_only=True)
    try:
        chip={r[0]:r[5] for r in list(book["Chip_data"].values)[1:] if r[0] and r[5]}
    finally:book.close()
    fam=refs/"Armenians_Illumina.fam"
    ids=[r.split()[1] for r in fam.read_text().splitlines()]
    if len(set(ids))!=len(ids) or set(ids)!=set(chip):raise ValueError("Array release and original S1 IDs differ")
    result=dict(released_array_ids=len(ids),exact_S1_ID_joins=len(ids),groups=dict(Counter(chip[i] for i in ids)),
                fam_sha256=sha256(fam.read_bytes()).hexdigest())
    if result["groups"]!={"Eastern":14,"Central":7,"Western":2}:raise ValueError("Reference group availability differs")
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--refs",type=Path,required=True);p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    result=dict(status="PASS",jar_sha256=sha256(a.jar.read_bytes()).hexdigest(),article="10.1016/j.ajhg.2024.10.022",figshare_sources=figshare_sources(a.refs),array_reference=chip_reference(a.refs),published=summarize(a.refs),s14=replays(a.refs,a.work),
                scope="All ten D-statistics workbooks and every original row. Genotype-to-statistic comparisons apply to fully matched S14 quartets across two public marker selections on release 7.0.1. Published source selections, laboratory treatments and the three historical outgroup donor IDs are not fully specified.",
                figure_S4_array_access="All 23 Figshare array IDs map to Table S1: 14 Eastern, 7 Central and 2 Western. The three S4 comparisons each require Sasun. Those genotypes are absent from this released array.")
    if not result["published"]["all_D_compatible_with_joint_print_precision"]:raise SystemExit("Unexplained printed D values")
    a.out.write_text(json.dumps(result,indent=2)+"\n")
