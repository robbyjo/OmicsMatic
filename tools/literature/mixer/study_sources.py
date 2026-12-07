"""Link the disorder-specific references cited by P035 to matching GWAS deposit metadata."""
import argparse
import csv
import json
import re
import xml.etree.ElementTree as ET
from urllib.request import urlopen
from pathlib import Path


# Original publication reference, repository article, inspected deposit version, matching filename predicate.
PGC = {
 "BIP":(13,14102594,2,r"^pgc-bip2021-all\.vcf"),
 "AN":(14,14671980,1,r"^pgcAN2.*gz$"),
 "ADHD":(15,22564390,1,r"^ADHD2022_iPSYCH.*gz$"),
 "ASD":(16,14671989,1,r"^iPSYCH-PGC_ASD.*gz$"),
 "SCZ":(17,19426775,7,r"^PGC3_SCZ_wave3.european.autosome.*gz$"),
 "TS":(18,14672232,1,r"^TS_Oct2018.gz$"),
 "OCD":(19,28707155,4,r"^daner_OCD_full_wo23andMe_190522.gz$"),
 "MD":(20,27061255,5,r"^pgc-mdd2025_no23andMe_eur_.*tsv.gz$"),
 "ANX":(22,31389910,1,r"^ANX_2026_daner.*gz$"),
 "PTSD":(23,26349322,3,r"^eur_ptsd(?:casecontrol)?_pcs_.*vcf.gz$"),
 "CUD":(26,14842692,1,r"^CUD_EUR_.*gz$"),
}
OTHERS = {
 "AUD":(21,"https://doi.org/10.1038/s41593-020-0643-5","Source distinguishes alcohol-use disorder from its broader problematic-alcohol-use meta-analysis. Verify the EUR case-control file and its sample before reuse."),
 "NIC":(24,"https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001532.v2.p1","FTND-based continuous phenotype; dbGaP or reasonable author request. P035 excluded two receptor loci and did not take NIC into the bivariate model."),
 "OUD":(25,"https://doi.org/10.1001/jamapsychiatry.2020.1206","The cited 2020 OPRM1 study uses opioid-exposed controls. An exact P035-harmonized release was not established."),
}
NOTES = {
 "ADHD":"Original 13-cohort GWAS used for the chromosome 21 rerun.",
 "AN":"Original freeze 2, 33-cohort GWAS used for the chromosome 21 rerun.",
 "ANX":"The current journal release excludes Utah; P035 cites the earlier preprint. Exact equality with the P035 input is unverified.",
 "MD":"Public full-genome EUR file excludes 23andMe. The P035-prepared GWAS and complete set of cohorts were not released with the MiXeR tables.",
 "OCD":"Full-genome candidate excludes 23andMe. P035 sample composition must be verified before a fit.",
 "PTSD":"Separate European full and European case-control-only files exist.",
 "CUD":"Separate European full and case-control files exist.",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--article",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    paper=ET.parse(args.article)
    records=[]
    for label in sorted(PGC.keys() | OTHERS.keys()):
        if label in PGC:
            ref, art, ver, expression = PGC[label]
            endpoint=f"https://api.figshare.com/v2/articles/{art}/versions/{ver}"
            with urlopen(endpoint, timeout=120) as response:
                metadata=json.load(response)
            files=[f for f in metadata["files"] if re.search(expression,f["name"])]
            if not files:
                raise ValueError("Unmatched deposited file: "+label)
            candidate=" | ".join(f["name"] for f in files)
            location=f"https://doi.org/10.6084/m9.figshare.{art}.v{ver}"
            note=NOTES.get(label,"Public source-GWAS candidate. Exact P035 variant processing and cohort inclusion remain unverified.")
        else:
            ref,location,note=OTHERS[label]
            candidate=""
        cite=paper.find(f'.//ref[@id="CR{ref}"]')
        doi=cite.find('.//pub-id[@pub-id-type="doi"]').text
        records.append(dict(trait=label,p035_reference=ref,source_publication_doi=doi,
            source_location=location,candidate_files=candidate,note=note))
    with args.out.open("x",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(records[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


if __name__=="__main__":
    main()
