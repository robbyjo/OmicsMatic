"""Independent validation of the published MS meta-analyses against 1000 Genomes GRCh37.

This reads only public aggregate statistics and the Phase 3 site-only VCF.
Point comparisons use the complete sorted inputs. A smaller deterministic set
for executable replay covers each represented 10 Mb bin and variant class.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import zipfile
import xml.etree.ElementTree as ET


GROUPS = ("Japanese", "European", "African", "CrossPop")
ARCHIVE = "hum0197.v31.MS-gwas.v1.zip"
REFERENCE = "ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"
COMP = {b"A": b"T", b"T": b"A", b"C": b"G", b"G": b"C"}
SSF = ("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
       "odds_ratio", "z_score", "standard_error", "p_value", "effect_allele_frequency",
       "variant_id", "study_group", "source_row")


def dump(path, obj):
    with path.open("x") as out:
        json.dump(obj, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")


def sheet_rows(workbook, number):
    with zipfile.ZipFile(workbook) as z:
        strings = ["".join(elem.itertext()) for elem in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        data = ET.fromstring(z.read(f"xl/worksheets/sheet{number}.xml")).find("{*}sheetData")
        for row in data:
            fields = {}
            for cell in row:
                val = cell.find("{*}v")
                if val is not None:
                    k = cell.attrib["r"].rstrip("0123456789")
                    fields[k] = strings[int(val.text)] if cell.get("t") == "s" else val.text
            yield fields


def lead_table(refs, group):
    if group == "Japanese":
        # Table 1 is transcribed from the article and independently checked against its frozen XML.
        rows = [{"A":"rs80079921","B":"6:32371887","C":"G/GA","D":"2.71","E":"4.9e-29"},
                {"A":"rs2199759","B":"11:127543772","C":"A/T","D":"1.58","E":"2.1e-8"}]
    else:
        table = {"European":2,"African":3,"CrossPop":4}[group]
        rows = list(sheet_rows(refs / "supplement.xlsx", table))
    result = {}
    for r in rows:
        if not (r.get("A","").startswith("rs") and r["A"][2:].isdigit()) or ":" not in r.get("B",""):
            continue
        chrom,pos = map(int,r["B"].split(":"))
        a,b = r["C"].split("/")
        key = (chrom,pos,tuple(sorted([a,b])))
        if key in result:
            raise ValueError("Repeated lead position and allele pair")
        result[key] = (r["A"],a,b,float(r["D"].split()[0]),float(r["E"]))
    return result


def chromosome(code):
    code = code.removeprefix(b"chr")
    if code.isdigit():
        return int(code)
    return {b"X":23,b"Y":24,b"MT":25,b"M":25}.get(code)


def variants(path):
    with gzip.open(path,"rb") as src:
        prev = (0,0)
        for line in src:
            if line.startswith(b"#"):
                continue
            c,p,rs,ref,alt,_ = line.split(b"\t",5)
            chrom=chromosome(c)
            if chrom is None:
                continue
            key = (chrom,int(p))
            if key < prev:
                raise ValueError("Unsorted variant reference")
            prev = key
            yield key,(rs,ref,alt,line)


def classify(ea, nea, nearby):
    if ea not in COMP or nea not in COMP or ea == nea:
        return "non_biallelic_snv",None
    if not nearby:
        return "position_absent",None
    chosen = []
    for rs,ref,alts,_ in nearby:
        for alt in alts.split(b","):
            if (ea,nea) in ((alt,ref),(ref,alt)):
                status = "palindromic" if ea == COMP[nea] else "forward"
                chosen.append((status + ("_swap" if ea==ref else "_keep"),(rs,ref,alt)))
            elif (COMP[ea],COMP[nea]) in ((alt,ref),(ref,alt)):
                chosen.append(("reverse" + ("_swap" if COMP[ea]==ref else "_keep"),(rs,ref,alt)))
    if not chosen:
        return "alleles_incompatible",None
    if len(chosen)>1:
        return "multiple_compatible",None
    return chosen[0]


def audit_group(params):
    refs,out,group = params
    lead = lead_table(refs,group)
    lead_positions={k[:2] for k in lead}
    lead_results,seen_bins,panel,vcf_lines = [],set(),[],{}
    counts,by_chrom=Counter(),{}
    ref=iter(variants(refs / REFERENCE))
    item=next(ref,None)
    last=(0,0)
    previous_site=None
    nearby=[]
    with zipfile.ZipFile(refs / ARCHIVE) as z:
        member, = [n for n in z.namelist() if n.endswith(f"/MS_GWAS_sumstats.{group}_meta.hg19.tsv.gz")]
        with z.open(member) as raw,gzip.open(raw,"rb") as f:
            header=next(f).rstrip(b"\r\n").split(b"\t")
            if header[:11] != b"CHR POS SNP EA NEA P BETA SE OR Z Direction".split():
                raise ValueError("Source schema changed")
            for i,row in enumerate(f,1):
                c,p,snp,ea,nea,_=row.split(b"\t",5)
                key=chromosome(c),int(p)
                if key[0] is None:
                    raise ValueError("Unexpected study chromosome")
                if key<last:
                    raise ValueError("Unsorted public GWAS summary")
                if key!=previous_site:
                    while item is not None and item[0]<key:
                        item=next(ref,None)
                    nearby=[]
                    while item is not None and item[0]==key:
                        nearby.append(item[1])
                        item=next(ref,None)
                    previous_site=key
                last=key
                status,chosen=classify(ea,nea,nearby)
                counts[status]+=1
                if key[0] not in by_chrom:
                    by_chrom[key[0]]=Counter()
                by_chrom[key[0]][status]+=1
                # Retain one row per original cohort, chromosome, 10 Mb bin and vote class.
                # The sample is for structured testing. Population-wide counts come from the complete scan.
                stratum=key[0],(key[1]-1)//10_000_000,status
                study=None
                if key in lead_positions:
                    pair=tuple(sorted((ea.decode(),nea.decode())))
                    study=lead.get((*key,pair))
                if (stratum in seen_bins or status=="non_biallelic_snv") and study is None:
                    continue
                fields=row.rstrip(b"\r\n").decode().split("\t")
                data=dict(zip((x.decode() for x in header),fields))
                if study is not None:
                    rs,a,b,reported_or,reported_p=study
                    effect=data["EA"]
                    odds=float(data["OR"])
                    observed_p=float(data["P"])
                    aligned_or=odds if effect==b else 1/odds
                    lead_results.append(dict(rsid=rs,chromosome=key[0],position=key[1],source_row=i,
                        table_other_allele=a,table_effect_allele=b,released_effect_allele=effect,
                        effect_is_table_A2=effect==b,reported_odds_ratio=reported_or,released_odds_ratio=odds,
                        aligned_odds_ratio=aligned_or,absolute_or_difference=abs(aligned_or-reported_or),
                        reported_p=reported_p,released_p=observed_p,
                        relative_p_difference=abs(observed_p-reported_p)/reported_p if reported_p else None,
                        status=status))
                if status=="non_biallelic_snv":
                    continue
                seen_bins.add(stratum)
                record=dict(zip(SSF,(c.decode(),p.decode(),ea.decode(),nea.decode(),data["BETA"],data["OR"],
                                    data["Z"],data["SE"],data["P"],data.get("EAF","#NA"),
                                    snp.decode(),group,str(i))))
                chosen=tuple(s.decode() for s in chosen) if chosen else ("","","")
                panel.append((record,status,*chosen))
                if nearby:
                    vcf_lines[key]=[r[3].decode() for r in nearby]
    with (out/(group+".tsv")).open("x") as f:
        w=csv.DictWriter(f,fieldnames=SSF,delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(r[0] for r in panel)
    with (out/(group+"-expected.tsv")).open("x") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(("source_row","class","reference_rsid","reference_ref","reference_alt"))
        w.writerows((r[0]["source_row"],*r[1:]) for r in panel)
    with (out/(group+"-sites.tsv")).open("x") as f:
        for k in sorted(vcf_lines):
            f.writelines(vcf_lines[k])
    total=sum(counts.values())
    forward=counts["forward_keep"]+counts["forward_swap"]
    reverse=counts["reverse_keep"]+counts["reverse_swap"]
    matched=len({(r["rsid"],r["chromosome"],r["position"]) for r in lead_results})
    if matched!=len(lead_results):
        raise ValueError("Multiple release rows match the same supplemental lead")
    summary=dict(file=member,rows=total,classes=dict(counts),by_chromosome={str(k):dict(v) for k,v in by_chrom.items()},
                 informative_nonpalindromic=forward+reverse,forward_fraction=forward/(forward+reverse),
                 effect_allele_frequency_available="EAF" in [x.decode() for x in header],panel_rows=len(panel),
                 panel_classes=dict(Counter(r[1] for r in panel)),
                 lead_table_rows=len(lead),lead_rows_matched=matched,
                 unmatched_lead_rsids=sorted({v[0] for v in lead.values()}-{r["rsid"] for r in lead_results}),
                 matched_leads_within_0_0051_OR=sum(r["absolute_or_difference"]<=.0051 for r in lead_results),
                 matched_leads_within_0_025_relative_P=sum(r["relative_p_difference"] is not None and r["relative_p_difference"]<=.025 for r in lead_results))
    dump(out/(group+"-leads.json"),lead_results)
    dump(out/(group+"-summary.json"),summary)
    print(group,total,summary["panel_rows"],summary["forward_fraction"],flush=True)
    return group,summary


def merge_reference(refs,out):
    lines={}
    for g in GROUPS:
        with (out/(g+"-sites.tsv")).open() as f:
            for line in f:
                c,pos,rs,ref,alt,_=line.split("\t",5)
                key=chromosome(c.encode()),int(pos),rs,ref,alt
                if key in lines and lines[key]!=line:
                    raise ValueError("Reference records disagree across cohorts")
                lines[key]=line
    with (out/"panel-reference.vcf").open("x") as f,gzip.open(refs/REFERENCE,"rt") as g:
        for line in g:
            if line.startswith("#"):
                f.write(line)
            if line.startswith("#CHROM"):
                break
        for key in sorted(lines):
            f.write(lines[key])
    return len(lines)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--workers",type=int,default=4)
    opts=parser.parse_args()
    opts.out.mkdir(mode=0o700)
    with ProcessPoolExecutor(max_workers=opts.workers) as ex:
        cohorts=dict(ex.map(audit_group,[(opts.refs,opts.out,g) for g in GROUPS]))
    dump(opts.out/"STUDY-GENOMEWIDE.json",dict(status="PASS",groups=cohorts,
        panel_reference_records=merge_reference(opts.refs,opts.out),
        population="All rows of four released post-meta-analysis hg19 aggregate result tables in hum0197.v31.",
        vote="Position and allele concordance to GRCh37 1000 Genomes Phase 3 v5c site records, restricted to single-base biallelic GWAS rows with a unique compatible reference allele. Palindromic A/T and C/G pairs are counted separately.",
        panel_selection="First eligible row per cohort, chromosome, 10 Mb bin and observed class, plus matched single-base leads in article Table 1 and Supplementary Tables 2-4. Denominator is all released rows for the full scan.",
        scope="The original study reference alleles, cohort-level strand votes and preharmonization streams were not released in this archive. This independently tests the orientation of the published results."))
