# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the released P137 outcome labels in memory. No per-person records are returned."""
from collections import Counter
import csv
import hashlib
import io
import json
import re
import urllib.request
import xml.etree.ElementTree as ET


ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/"
XML = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695633.1/PMC12695633.1.xml"
REPOSITORY = ("https://raw.githubusercontent.com/elakatos/EPICC_immune_analysis/"
              "1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/")
INDEX = "https://data.mendeley.com/public-api/datasets/cjfmmc95dm/files?folder_id={}&version=2"

# Sizes and digests for the three data files are pinned from Mendeley v2 file
# metadata. Fetch their identical GitHub copies, without needing a repository login.
TABLES = {
    "dna": ("ListDNAPass.EPICC.txt", "root", "db4dc3b8-5871-4409-b0a1-0925b3916136",
            39804, "d984852c7b53873736a4ca32aefeaf214992a19d0835685bc807913bb791a921"),
    "burden": ("Burden/Burden_master_table.allsample.txt", "a2c05d2d-0509-4902-a327-d94ac887cc5e",
               "f5054d50-a608-462e-b099-f5a1c9318bde",
               74481, "c0e6a25735db702cbeb77755a9e5f894811514680df63cbc62aeb9b06e311cb8"),
    "manual": ("Immune_escape/EPICC_escape_perPatient.manual.txt", "d7bb9ed5-fd49-4c18-aa7e-066a0649559d",
               "47b067eb-2535-4313-a817-e2757baf1ffe",
               911, "f053f69b3e2949ca723288d261f30032354d926312dee90166e78de9ad320563"),
}
SOURCES = {
    "methods": (XML, 173469, "7624e120d8d8c4dedd44a2c9747667ca0122063cd2a0795b72c14cb845420ddc"),
    "setup": (REPOSITORY + "0.basics.R", 1524,
              "4384015a7e9018b11c61cd080300a7d6711722e90ec19356e46386c9109c0412"),
    "processing": (REPOSITORY + "1.proc.total_burden.R", 15021,
                   "bf1c3bdcee1c0879e1e193fccdec4713890e31e9ba9cb84212cde2dd189a95c8"),
    "figure": (REPOSITORY + "1.fig.overview.R", 12333,
               "62aa7013f7d9e4c92cb894e19db3729040ef5b9a15ba009059ae4d857d2f8ad7"),
}


def require(ok, reason):
    if not ok:
        raise ValueError("P137 " + reason)


def read_source(records, name, url, size, digest):
    with urllib.request.urlopen(url, timeout=60) as response:
        data = response.read(size + 1)
    actual = hashlib.sha256(data).hexdigest()
    require(len(data) == size and actual == digest, name + " source mismatch")
    records[name] = dict(url=url, bytes=len(data), sha256=actual)
    return data.decode("utf-8")


def read_table(records, name, key):
    path, folder, identifier, size, digest = TABLES[name]
    text = read_source(records, name, REPOSITORY + "EPICC_example/" + path, size, digest)
    records[name].update(mendeley_index=INDEX.format(folder), mendeley_file_id=identifier)
    rows = csv.DictReader(io.StringIO(text, newline=""), delimiter="\t")
    require(rows.fieldnames and len(set(rows.fieldnames)) == len(rows.fieldnames), name + " headers")
    result = {}
    for row in rows:
        require(None not in row and None not in row.values(), name + " width")
        require(row[key] and row[key] not in result, name + " invalid or duplicate key")
        result[row[key]] = row
    return result


def article_checks(xml):
    root = ET.fromstring(xml)
    section = root.find(".//body//sec[@id='Sec18']")
    require(section is not None and section.findtext("title") == "LOH in HLA", "methods section")
    criteria, review = [" ".join("".join(p.itertext()).split()) for p in section.findall("p")]
    require(all(x in criteria for x in ("minor allele copy number of 0", "lower than 0.01",
                                        "below 0.5", "strictly below 0.7", "above 0.75", "above 10")),
            "decision thresholds")
    require(all(x in review for x in ("18 deep-sequenced", "two were found", "four were identified",
                                      "one region", "six samples", "25 regions")), "review counts")
    require(any("four out of five cancers with HLA LOH" in " ".join("".join(p.itertext()).split())
                for p in root.findall(".//body//p")), "reported cancer count")
    return dict(url=ARTICLE + "#Sec18", sequenza_candidate_minor_cn=0,
                imbalance="P < 0.01", loss_requires_imbalance=True, lost_cn_lt=0.5,
                lost_ci_upper_lt=0.7, retained_cn_gt=0.75, mismatches_gt=10,
                concordant_deep_loss=18, lohhla_only_false_positives=2,
                lohhla_only_reclassified_imbalance=4, sequenza_only_accepted=1,
                sequenza_only_accepted_with_adjacent_evidence=6, confirmed_imbalance_regions=25,
                reported_cancers_with_loss=5, reported_clonal_or_near_clonal=4)


def cohort_checks(dna, burden, manual, source):
    require(dna.keys() == burden.keys() and len(dna) == 495, "sample join")
    require(set(x["Patient"] for x in burden.values()) == manual.keys() and len(manual) == 29,
            "patient join")
    # Read the authors' MSI recoding as data. No R code is executed.
    group = re.search(r"^msiList <- c\(([^)]+)\)", source["setup"], re.M)
    exception = re.search(r"Patient=='([^']+)' \| burdenPerReg\.df\$Tissue=='Cancer'", source["processing"])
    require(group and exception, "missing tissue rule")
    listed = set(re.findall(r"'([^']+)'", group[1]))
    require(len(listed) == 6 and exception[1] in listed, "MSI group")
    require("EPICC_escape_master_file.txt" in source["processing"] and "fill=HLAloh" in source["figure"],
            "outcome provenance")
    changes = Counter()
    for sample, row in burden.items():
        d, patient = dna[sample], row["Patient"]
        require(all(row[k] == d[k] for k in ("Patient", "Type", "SampleType", "Tissue")), "DNA metadata")
        require(abs(float(row["Purity"]) - float(d["Purity"])) < 1e-12, "purity mismatch")
        require(row["patEscape"] == row["PatEscape"] == manual[patient]["Escape"], "manual escape label")
        expected = patient in listed and (patient == exception[1] or row["Tissue"] == "Cancer")
        require(row["MSI"] == ("MSI" if expected else "MSS"), "MSI recode")
        if row["MSI"] != d["MSI"]:
            changes[d["MSI"] + "_to_" + row["MSI"]] += 1
    require(changes == {"MSS_to_MSI": 63, "MSI_to_MSS": 3}, "MSI differences")
    return dict(samples=len(dna), patients=len(manual), dna_metadata_matches=len(burden),
                absolute_purity_tolerance=1e-12, manual_escape_matches=len(burden),
                msi_recoded_matches=len(burden), msi_changes=dict(changes))


def outcomes():
    """Return aggregate study checks. Raise on source drift or an unexpected discrepancy."""
    records = {}
    source = {name: read_source(records, name, *args) for name, args in SOURCES.items()}
    methods = article_checks(source["methods"])
    dna = read_table(records, "dna", "Sample")
    burden = read_table(records, "burden", "Sample")
    manual = read_table(records, "manual", "Patient")
    cohort = cohort_checks(dna, burden, manual, source)
    rows = list(burden.values())
    totals = Counter(r["HLAloh"] for r in rows)
    depth = {t: dict(Counter(r["HLAloh"] for r in rows if r["Type"] == t)) for t in ("Deep", "LP")}
    require(totals == {"AI": 29, "FALSE": 409, "LOH": 54, "weak_evidence_LOH": 3}, "sample counts")
    require(depth == {"Deep": {"LOH": 25, "AI": 29, "FALSE": 174},
                      "LP": {"LOH": 29, "weak_evidence_LOH": 3, "FALSE": 235}}, "depth counts")
    reviewed = (methods["concordant_deep_loss"] + methods["sequenza_only_accepted"] +
                methods["sequenza_only_accepted_with_adjacent_evidence"])
    require(depth["Deep"]["LOH"] == reviewed, "published deep LOH arithmetic")
    tissues = Counter(r["Tissue"] for r in rows)
    require(tissues == {"Cancer": 470, "Adenoma": 25}
            and all(r["HLAloh"] == "FALSE" for r in rows if r["Tissue"] == "Adenoma"), "tissue counts")
    loss = {r["Patient"] for r in rows if r["HLAloh"] == "LOH"}
    deep_loss = {r["Patient"] for r in rows if r["Type"] == "Deep" and r["HLAloh"] == "LOH"}
    require(len(loss) == 6 and deep_loss == loss, "loss patient count")
    return dict(status="PASS", paper="P137", article=ARTICLE, sources=records,
                dataset="https://data.mendeley.com/datasets/cjfmmc95dm/2",
                attribution="Lakatos and Gunasri, EPICC_Immune v2, CC BY-NC 3.0",
                methods=methods, cohort=cohort, tissues=dict(tissues), labels=dict(totals), by_depth=depth,
                deep_loss_after_review=reviewed, patients_with_loss=len(loss),
                patients_with_deep_loss=len(deep_loss),
                patient_count_discrepancy=len(loss) - methods["reported_cancers_with_loss"],
                caveats=[
                    "These are published sample labels. No allele measurements or paired-read calls were recomputed.",
                    "The deep LOH total agrees with the review arithmetic. The identities of the reviewed samples "
                    "and the direction of disagreement cannot be inferred from it.",
                    "The paper reports five cancers with LOH. Six patients have a deep cancer LOH label in the "
                    "public table. The reason remains unresolved.",
                    "The 29 deep AI labels include more than the 25 regions with concordant imbalance. "
                    "The paper describes four additional reclassifications. Their identities remain unverified.",
                    "The separate manual file records overall escape status. It cannot validate an HLA call.",
                    "Preserve the low-pass weak-evidence category and review discordant assessments manually.",
                ])


if __name__ == "__main__":
    print(json.dumps(outcomes(), indent=2, sort_keys=True))
