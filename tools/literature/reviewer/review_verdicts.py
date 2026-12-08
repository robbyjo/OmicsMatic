"""Recompute the four uncollapsed votes and both published agreement definitions."""
from collections import Counter, defaultdict
import csv
import json
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def check(root):
    direct = defaultdict(list)
    analysts = defaultdict(list)
    with (root/"refs/author-table.tsv").open() as handle:
        rows = list(csv.DictReader(handle,delimiter="\t"))
    with ZipFile(next((root/"refs").glob("*.xlsx"))) as workbook:
        strings=["".join(e.itertext()) for e in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
        sheet=ET.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
    columns=list(rows[0]); source_sheets={}
    for line in sheet.findall(".//{*}row"):
        number=int(line.attrib["r"])
        if number<=3: continue
        cells={}
        for cell in line:
            v=cell.findtext("{*}v")
            if v is None: continue
            letter=re.match(r"[A-Z]+",cell.attrib["r"])[0]
            if len(letter)>1 or ord(letter)-65>=len(columns): continue
            text=strings[int(v)] if cell.get("t")=="s" else v
            if re.fullmatch(r"[0-9]+\.0",text):text=text[:-2]
            cells[columns[ord(letter)-65]]=text
        if "Sample" in cells: source_sheets[cells["Sample"]]=cells
    assert len(source_sheets)==len(rows)
    checked=Counter()
    for row in rows:
        for col, val in row.items():
            source_val=source_sheets[row["Sample"]].get(col,"")
            if val.strip().lower()==source_val.strip().lower(): checked["equivalent"]+=1
            else: checked["different_"+col]+=1
    allvotes, by_locus = [], defaultdict(list)
    annotations = Counter()
    order = ["normal","intermediate","full-expansion","double-expansion"]
    for row in rows:
        sample,locus = row["Sample"],row["Locus"]
        source = json.loads((root/"published"/sample/"flipbook_metadata.json").read_text())
        raw = lambda key: re.sub("<[^>]+>","",str(source[key])).strip().lower()
        eh,pcr = row["EH_verdict"].lower(),row["PCR_verdict"].lower()
        assert raw("PCR_verdict") == pcr and raw("EH_verdict")==eh and raw("Locus (Inheritance)")==locus.lower()
        votes = [row[f"Analyst{i}"].lower() for i in range(1,13)]
        isbin = locus.split()[0].upper() in {"FMR1","C9ORF72"}
        compare = lambda pred: (pred == pcr, (pred!="normal") == (pcr!="normal"))
        full,binary = compare(eh)
        figure = binary if isbin else full
        for i, vote in enumerate(votes,1):
            a,b = compare(vote)
            analysts[i].append((a,b if isbin else a,b))
        freq=Counter(votes)
        maxn=max(freq.values()); modes=[m for m in order if freq[m]==maxn]
        dissent=len(votes)-maxn
        assert raw("MostCommonAnalystResponse") in modes
        annotations["github_num_analysts_match_exact_fourclass"]+=int(source["NumAnalystsMatchedPcr"])==votes.count(pcr)
        annotated=raw("EH_matched_PCR").endswith("yes")
        annotations["github_EH_match_flag_fourclass"]+= annotated==full
        annotations["github_EH_match_flag_Fig4D"]+= annotated==figure
        direct["genotypes.tsv"].append((sample,locus,pcr,eh,",".join(modes),len(modes)>1,maxn,dissent,full,figure,binary))
        record=(dissent,len(modes)>1,full,figure,binary)
        allvotes.append(record);by_locus[locus].append(record)
    for i, verdicts in analysts.items():
        direct["analysts.tsv"].append((f"Analyst{i}",len(verdicts),*map(sum,zip(*verdicts))))
    for locus, records in by_locus.items():
        dissent,ties,full,figure,binary = zip(*records)
        direct["loci.tsv"].append((locus,len(records),sum(dissent),sum(dissent)/len(dissent),
                    dissent.count(0),sum(n>=3 for n in dissent),sum(ties),sum(full),sum(figure),sum(binary)))
    n=len(rows);d,t,f,g,b=zip(*allvotes);mean=sum(a[-1] for a in direct["analysts.tsv"])/12
    direct["summary.tsv"].append((n,12,n*12,d.count(0),sum(i>=3 for i in d),sum(t),sum(f),sum(g),
            n-sum(g),sum(i==0 and j for i,j in zip(d,g)),sum(i==0 and not j for i,j in zip(d,g)),sum(b),mean))
    public=dict(genotypes=n,loci=len(by_locus),reviewers=12,reviewer_verdicts=n*12,unanimous=d.count(0),
        three_or_more_dissent=sum(i>=3 for i in d),tied_modes=sum(t),EH_matches_four_class=sum(f),
        EH_matches_Fig4D=sum(g),Fig4D_unanimous_when_agree=direct["summary.tsv"][0][9],
        Fig4D_unanimous_when_disagree=direct["summary.tsv"][0][10],EH_matches_binary=sum(b),
        mean_analyst_binary_matches=mean,mean_analyst_four_class_matches=sum(a[2] for a in direct["analysts.tsv"])/12,
        FMR1_four_class_dissent_per_genotype=next(a[3] for a in direct["loci.tsv"] if a[0].startswith("FMR1")),
        publisher_S1_vs_figure_archive=dict(checked),independent_github_annotations=dict(annotations))
    return direct,public,rows
