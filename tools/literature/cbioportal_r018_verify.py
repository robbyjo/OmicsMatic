"""Check both MSK-MET releases independently against the native clinical-cohort outputs.

Usage: python cbioportal_r018_verify.py authors-data.zip current-source result-directory
current-source is the verified retrieve source/ directory. result-directory contains the
paper-pinned/, current/ and model/ outputs documented in R018.md. Writes aggregate JSON only.
"""
from pathlib import Path
from collections import Counter
import csv
import io
import json
import sys
import zipfile


def rows(path):
    with path.open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def verify(open_file, result):
    def clinical(name, key):
        with open_file(name) as raw:
            lines=io.TextIOWrapper(raw, encoding="utf-8")
            table=csv.DictReader((line for line in lines if not line.startswith("#")),delimiter="\t")
            data={}
            for row in table:
                assert row[key] not in data
                data[row[key]]=row
            return data

    samples=clinical("data_clinical_sample.txt","SAMPLE_ID")
    patients=clinical("data_clinical_patient.txt","PATIENT_ID")
    with open_file("data_mutations.txt") as raw:
        table=csv.reader(io.TextIOWrapper(raw,encoding="utf-8"),delimiter="\t")
        header=next(table)
        pos=header.index("Tumor_Sample_Barcode")
        counts=Counter(row[pos] for row in table)
    purity={key for key,row in samples.items() if row["TUMOR_PURITY"] not in ("NA","","N/A")}
    repeated={key for key,n in counts.items() if n>=2}
    expected=purity & repeated
    got=rows(result/"cohort.tsv")
    assert len(got)==len(expected) and {row["sample_id"] for row in got}==expected
    for row in got:
        key=row["sample_id"]
        s=samples[key]
        p=patients[s["PATIENT_ID"]]
        assert row["patient_id"]==s["PATIENT_ID"] and int(row["mutation_rows"])==counts[key]
        for field in ("ONCOTREE_CODE","TUMOR_PURITY","SAMPLE_TYPE"):
            assert row["sample."+field]==s[field]
        for field in ("OS_MONTHS","OS_STATUS"):
            assert row["patient."+field]==p[field]
    groups=Counter(samples[key]["SAMPLE_TYPE"] for key in expected)
    assert {r["sample.SAMPLE_TYPE"]:int(r["samples"]) for r in rows(result/"groups.tsv")}==groups
    return expected, dict(samples=len(samples), patients=len(patients), maf_rows=sum(counts.values()),
        any_mutation=len(counts), at_least_two_maf_rows=len(repeated), known_purity=len(purity),
        eligible=len(expected), by_sample_type=dict(groups), comparison="Exact sample IDs, MAF counts and selected clinical fields")


def main(archive,current,result):
    with zipfile.ZipFile(archive) as source:
        historical,h=verify(lambda name:source.open("data/msk_met_2021/"+name),result/"paper-pinned")
    new,c=verify(lambda name:(current/name).open("rb"),result/"current")
    eligible_patients={row["patient_id"] for row in rows(result/"paper-pinned"/"cohort.tsv")}
    model={}
    for name in ("clinical","genomic","input"):
        counts={row["sample_id"]:int(row["rows"]) for row in rows(result/"model"/(name+".tsv"))}
        ids=set(counts)
        prepared=historical if name=="input" else eligible_patients
        key="SAMPLE_ID" if name=="input" else "PATIENT_ID"
        model[name]=dict(identifier=key,rows=sum(counts.values()),specimens=len(ids),two_or_more=sum(n>=2 for n in counts.values()),
                         prepared_and_in_model=len(prepared&ids),prepared_absent=len(prepared-ids),
                         in_model_outside_preparation=len(ids-prepared))
    report=dict(historical=h,current=c,release_comparison=dict(shared=len(historical&new),
                historical_only=len(historical-new),current_only=len(new-historical)),
                archived_INCOMMON=model,paper_reported_survival_tumors=21937)
    out=result/"verification.json"
    out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report))


if __name__=="__main__":
    main(*(Path(x) for x in sys.argv[1:]))
