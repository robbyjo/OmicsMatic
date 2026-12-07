"""Summarize published final assembly metrics by explicit submitter name tag; consume numeric quality fields only."""
from argparse import ArgumentParser
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re
from statistics import median
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def paper_metrics(path):
    assert sha256(path.read_bytes()).hexdigest()=="6c78cc6a3681087c1d731be6bede2c122560de1962b5ceba01b21dde9a91713f"
    groups=defaultdict(list)
    with ZipFile(path) as book:
        strings=["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        with book.open("xl/worksheets/sheet1.xml") as raw:
            for _,r in ET.iterparse(raw,events=("end",)):
                if not r.tag.endswith("}row"):
                    continue
                n=int(r.get("r"))
                if n>1008:
                    break
                values={}
                for c in r.findall("{*}c"):
                    key=re.sub(r"\d+$","",c.get("r"))
                    if key not in {"C","D","E","F","H","J","K"}:
                        continue
                    v=c.findtext("{*}v")
                    if v is not None:
                        values[key]=strings[int(v)] if c.get("t")=="s" else v
                if n==8:
                    assert [values[k] for k in ("C","D","E","F","H","J","K")]==[
                        "Partipant ID_assembly method.MAG number.mod2","mean ± SD, TPM-normalized","Contigs","Length (kb)","N50 (bp)","Completeness (%)","Contamination (%)"]
                if n<9:
                    continue
                match=re.fullmatch(r"P\d+C\d+(?:Cat)?_(metabat\.|maxbin\.|bin\.|cluster_)\d+(?:_sub)?\.mod\d+",values["C"])
                if not match:
                    raise ValueError("Unexpected author method tag; review the unreported category before publishing")
                label={"metabat.":"explicit_metabat","maxbin.":"explicit_maxbin","bin.":"generic_bin","cluster_":"generic_cluster"}[match[1]]
                bp=Decimal(values["F"])*1000
                assert abs(bp-bp.to_integral_value())<Decimal(".00001")
                abundance=values["D"].split(" ± ")
                assert len(abundance)==2
                mean,sd=(float(x.replace(",","")) for x in abundance)
                assert mean>=0 and sd>=0
                value=dict(baseline_mean_TPM=mean,baseline_sd_TPM=sd,contigs=int(values["E"]),length=int(bp.to_integral_value()),n50=int(values["H"]),
                           completeness=float(values["J"]),contamination=float(values["K"]))
                assert value["contigs"]>=1 and 0<value["n50"]<=value["length"]
                groups[label].append(value)
                r.clear()
    data={}
    for tag,rows in groups.items():
        data[tag]=dict(final_mags=len(rows),contigs=sum(r["contigs"] for r in rows),base_pairs=sum(r["length"] for r in rows),
                       medians={k:median(r[k] for r in rows) for k in rows[0]},
                       ranges={k:[min(r[k] for r in rows),max(r[k] for r in rows)] for k in rows[0]})
    assert {k:r["final_mags"] for k,r in data.items()}=={"explicit_metabat":254,"explicit_maxbin":339,"generic_bin":325,"generic_cluster":82}
    return dict(status="PASS",source="P037 Supplementary Table 1(a), rows 9–1008, columns C/D/E/F/H/J/K",published_final_mags=sum(len(r) for r in groups.values()),
                tags=data,explicit_meta_or_max=593,unspecified=407,clinical_sequences_read=0,
                attribution="These are submitter method tags in final identifiers after consolidation and curation. Generic tags are left unassigned; earlier candidate bins are not available from this table.")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__);p.add_argument("--workbook",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.write_text(json.dumps(paper_metrics(a.workbook),indent=2)+"\n")
