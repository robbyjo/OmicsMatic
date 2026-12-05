"""Verify original mosdepth study commands, published reference intervals and aggregate Table 3 from Table S4."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path
import statistics
from urllib.parse import quote
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "docs/literature/mosdepth/STUDY-SOURCES.json"
P216 = "https://raw.githubusercontent.com/ValeraKus/mLOY_Exomes/9244f6760b0a3200ad45389a65798217a05a49dc/"
P036 = "https://raw.githubusercontent.com/oriolpich/normal_tissues_nature_2025/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/"
P214 = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13277683.1/"
URLS = {key:P216+quote(key) for key in (
    "README.md","scripts/3_run_mosdepth.sh ","scripts/3_4_run_mosdepth_normalize.wdl",
    "scripts/4_NormalizeByGCcontentGroups.R","scripts/1_choose_chrY_exons.R","scripts/2_match_autosomal_exons.R",
    "scripts/6_mLOY_analysis.Rmd","resources/exome_capture_matched_intervals.bed",
    "resources/exome_capture_matched_intervals.groups.bed","LICENSE")}
URLS.update({"P214/mmc2.xlsx":P214+"mmc2.xlsx","P214/mmc3.zip":P214+"mmc3.zip",
    "P036/module":P036+"src/duplex_nf/DuplexPipe/modules/preprocessing.nf",
    "P036/coverage_sites":P036+"src/preprocessing/coverage_sites.py","P036/README":P036+"src/preprocessing/README.md"})

for number in range(2,6):
    name = "mmc"+str(number)+".xlsx"
    URLS["P216/"+name] = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/"+name


def exon_tables(resources, expected):
    result = {}
    for i in range(2,6):
        name = "P216/mmc"+str(i)+".xlsx"
        wb = load_workbook(BytesIO(resources[name]),read_only=True,data_only=True)
        try:
            sheet = wb.active
            title = sheet.cell(1,1).value
            headings = list(next(sheet.iter_rows(min_row=5,max_row=5,values_only=True)))
            indices = [headings.index(k) for k in ("Chrom","start","end","exon_group")]
            rows = [tuple(str(row[c]) for c in indices) for row in sheet.iter_rows(min_row=6,values_only=True)
                    if isinstance(row[indices[0]],str) and row[indices[0]].startswith("chr")]
        finally:
            wb.close()
        auto = Counter(r[3] for r in rows if r[0]!="chrY")
        y = [r for r in rows if r[0]=="chrY"]
        target_groups={r[3] for r in y}
        entry = dict(table=title,reference_intervals=len(rows),y_exons=len(y),distinct_y_groups=len(target_groups),
                     y_groups_without_autosomal_controls=len(target_groups-set(auto)),
                     autosomal_groups_without_y_exons=len(set(auto)-target_groups),
                     control_exons_per_group=dict(sorted(Counter(auto.values()).items())))
        if i==2:
            need(rows==expected,"Original journal exons and subclasses differ from the software release")
            entry["all_tagged_coordinates_groups_and_row_order_equal"]=True
        result["S"+str(i-1)] = entry
    return result


def need(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(url):
    with urlopen(Request(url,headers={"User-Agent":"OmicsMatic paper-source audit"}),timeout=120) as response:
        return response.read()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def study214(resources, frozen):
    doc = ET.fromstring(gzip.decompress((frozen/"PMC13277683.xml.gz").read_bytes()))
    table, = [t for t in doc.findall(".//table-wrap") if t.findtext("label") == "Table 3"]
    publication = [[("".join(c.itertext())).strip() for c in row] for row in table.findall(".//tr")][1:]
    wb = load_workbook(BytesIO(resources["P214/mmc2.xlsx"]),read_only=True,data_only=True)
    try:
        sheet = wb["Table S5"]
        record, = [list(r) for r in sheet.values if r[0] == "Depth of coverage"]
        rows = iter(wb["Table S4"].values)
        header = next(rows)
        depth_index = header.index("lrWGS Mean Coverage (x)")
        source_index, extraction_index = header.index("Sample Type "), header.index("Type of Extraction")
        groups = defaultdict(list)
        for row in rows:
            value = row[depth_index]
            if value is None:
                continue
            source = {"OraCollect Buccal":"Buccal"}.get(row[source_index],row[source_index])
            extraction = "unknowna" if row[extraction_index] == "External" else row[extraction_index]
            groups[(source,extraction)].append(value)
            groups[("All samples","all")].append(value)
    finally:
        wb.close()
    need(record[1] == "MosDepth (v0.3.11)" and "--by 500 --no-per-base --use-median" in record[2],
         "Unexpected P214 command in Table S5")
    for source,method,n,formatted,*_ in publication:
        data = groups[(source,method)]
        expected = f"{statistics.mean(data):.1f} ({statistics.stdev(data):.2f})"
        need(len(data) == int(n) and formatted == expected, "Published subgroup or total coverage summary differs")
    with ZipFile(BytesIO(resources["P214/mmc3.zip"])) as archive:
        names = archive.namelist()
        need(len(names) == 1 and names[0].endswith(".R") and b"lrWGS Mean Coverage" in archive.read(names[0]),
             "Unexpected coverage plotting archive")
    return dict(supplement_software_row=record,figure_code_members=names,
        columns_used=[header[source_index],header[extraction_index],header[depth_index]],
        published_summary_comparison=dict(supplemental_records=len(groups[("All samples","all")]),
        table_3_rows_checked=len(publication),population_and_subgroup_counts_match=True,
        all_mean_and_sample_sd_at_published_precision_match=True),
        evidence_scope="The workbook reproduces Table 3 from reported sample means. It contains no alignments or 500-base median-window depth tracks.")


def study216(resources):
    key = "resources/exome_capture_matched_intervals"
    plain = [line.split("\t") for line in resources[key+".bed"].decode().splitlines()]
    labeled = [line.split("\t") for line in resources[key+".groups.bed"].decode().splitlines()]
    need(plain == [row[:3] for row in labeled] and len(set(map(tuple,plain))) == len(plain),
         "Released named and unnamed BED axes differ")
    controls = Counter(row[4] for row in labeled if row[3] == "0")
    ys = [row for row in labeled if row[3] == "1"]
    need(all(row[0]=="chrY" for row in ys) and set(controls) == {row[4] for row in ys} and
         len(controls) == len(ys), "The released Y/normalization group assignment changed")
    overview = resources["README.md"].decode()
    need("mosdepth tool version 0.3.3" in overview, "Original v1 requirement changed")
    shell, = [r.strip() for r in resources["scripts/3_run_mosdepth.sh "].decode().splitlines() if r.startswith("mosdepth ")]
    wdl, = [r.strip() for r in resources["scripts/3_4_run_mosdepth_normalize.wdl"].decode().splitlines() if r.lstrip().startswith("mosdepth ")]
    matching = resources["scripts/2_match_autosomal_exons.R"].decode()
    need(all(token in matching for token in ('library("Biostrings")','letterFrequency(','library("MatchIt")','matchit(',
            'method = "nearest"', 'ratio=100')), "Published matching settings changed")
    norm = resources["scripts/4_NormalizeByGCcontentGroups.R"].decode()
    need("median(coverage)" in norm and "coverage/median_norm" in norm and "median(chrY_norm)" in norm,
         "Published group-median procedure changed")
    journal = exon_tables(resources,[(r[0],r[1],r[2],r[4]) for r in labeled])
    return dict(journal_reference_panels=journal,release_tag="v1",release_commit="9244f6760b0a3200ad45389a65798217a05a49dc",
        release_doi="10.5281/zenodo.14205915",mosdepth_requirement="0.3.3",shell_command=shell,wdl_command=wdl,
        matched_bed_rows=len(plain),matched_y_exons=len(ys),matched_autosomal_exons=sum(controls.values()),
        autosomes_per_y_exon_distribution=dict(sorted(Counter(controls.values()).items())),
        downstream="The R script joins regional coverage by coordinates, uses the median of autosomal coverage within each subclass, divides the Y exon coverage by that median, and takes the median across Y exons.")


def evidence(frozen):
    with ThreadPoolExecutor(max_workers=6) as pool:
        files = dict(zip(URLS,pool.map(fetch,URLS.values())))
    source = files["P036/module"].decode().splitlines()
    command, = [[i,l.strip()] for i,l in enumerate(source,1) if l.lstrip().startswith("mosdepth --threads")]
    need("mosdepth=0.3.5" in "\n".join(source) and "--by" in command[1], "P036 command changed")
    filters = files["P036/coverage_sites"].decode()
    need(all(s in filters for s in ("df['depth']>1000","len(toapp)*0.75","len(d)>min_num_samples_coverage",
        "d['depth'].median()","mean_c>median_cov","median_cov = 15000","nd.sort().merge()")),"P036 cohort-site logic changed")
    return dict(sources={k:dict(url=u,bytes=len(files[k]),sha256=digest(files[k])) for k,u in URLS.items()},
        P036=dict(workflow_version="0.3.5",line=command[0],command=command[1],
             downstream="Select compressed per-base rows above depth 1,000. Group by chromosome/start, require more than 75% of the number of files and median depth above 15,000, then merge intervals."),
        P214=study214(files,frozen),P216=study216(files))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml-cache",type=Path,required=True)
    ap.add_argument("--write",action="store_true")
    a = ap.parse_args()
    output = (json.dumps(evidence(a.xml_cache),indent=2,ensure_ascii=False)+"\n").encode()
    if a.write:
        OUT.write_bytes(output)
    else:
        need(OUT.read_bytes()==output,"Source manifest differs from public references")
    print("Verified the three studies' commands, P214's published Table 3 and P216's exon reference design.")
