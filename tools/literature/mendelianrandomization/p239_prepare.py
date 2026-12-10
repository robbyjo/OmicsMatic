"""Prepare a human APOC3 example with aligned summary effects and 1000 Genomes signed LD."""
import argparse
import csv
import hashlib
import io
import json
import subprocess
import urllib.request
from pathlib import Path
from statistics import NormalDist, correlation

SPRINGER = "https://static-content.springer.com/esm/art%3A10.1038%2F"
BOOKS = {
    "Data-S1.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12335671.2/mmc2.xlsx",
                     "c34dbbf60b854455d9d7eaf5bec5fb2655f8c5c1290d2cee9b812a4e71cb0eb4"),
    "deCODE-pQTL.xlsx": (SPRINGER+"s41588-021-00978-w/MediaObjects/41588_2021_978_MOESM4_ESM.xlsx",
                         "e3f907a11b452f979db8241ed852c1542d00ed5373c39b53c6a79702f8b80ef6"),
    "MVP-reported.xlsx": (SPRINGER+"s41588-022-01078-z/MediaObjects/41588_2022_1078_MOESM4_ESM.xlsx",
                          "05e8dbd2aeb92f9c9cb316b6dfc99ad3bf4e53c6def8a9947a4596badddaa538"),
}
FINN = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_NAFLD.gz"
VCF = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/"
       "20190312_biallelic_SNV_and_INDEL/ALL.chr11.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz")
SAMPLES = "https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
FIELDS = ["variant_id","effect_allele","other_allele","beta_exposure","se_exposure","beta_outcome","se_outcome"]


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, header, rows):
    with path.open("x") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def query(cache, *args):
    return subprocess.check_output(["tabix", *args], cwd=cache, text=True, timeout=180)


def check_generations():
    for url, expected in [(FINN,"1729594049383918"),(FINN+".tbi","1729595077858412")]:
        with urllib.request.urlopen(urllib.request.Request(url,method="HEAD"),timeout=45) as response:
            if response.headers["x-goog-generation"] != expected:
                raise ValueError("FinnGen source generation changed for "+url)

def get_ld(cache, rows):
    with urllib.request.urlopen(SAMPLES, timeout=45) as response:
        panel = response.read()
    populations = {r["sample"]: r["super_pop"] for r in csv.DictReader(io.StringIO(panel.decode()), delimiter="\t")}
    sample_ids = query(cache,"-H",VCF).splitlines()[-1].split("\t")[9:]
    europeans = {s for s,pop in populations.items() if pop == "EUR"}
    if len(set(sample_ids)) != len(sample_ids) or len(europeans) != 503 or not europeans.issubset(sample_ids):
        raise ValueError("The GRCh38 panel does not uniquely contain all 503 Phase 3 EUR individuals")
    indexes = [i for i,s in enumerate(sample_ids,start=9) if s in europeans]
    membership = {"vcf_samples":len(sample_ids), "phase3_annotated_samples":len(populations),
                  "vcf_only":len(set(sample_ids)-populations.keys()),
                  "annotation_only":len(populations.keys()-set(sample_ids)), "included_EUR":len(indexes)}
    genotypes = []
    frequencies = {}
    for row in rows:
        region = f"11:{row['pos']}-{row['pos']}"
        records = [v.split("\t") for v in query(cache,VCF,region).splitlines()]
        matches = [v for v in records if set(v[3:5]) == {row["allele"],row["other"]}]
        if len(matches) != 1:
            raise ValueError("Expected one reference allele match at "+region)
        v = matches[0]
        coded = "1" if row["allele"] == v[4] else "0"
        gt = v[8].split(":").index("GT")
        haps = []
        for i in indexes:
            pair = v[i].split(":")[gt].split("|")
            if len(pair) != 2 or not set(pair) <= {"0","1"}:
                raise ValueError("Incomplete phased genotype at "+region)
            haps.append(tuple(int(a == coded) for a in pair))
        genotypes.append(haps)
        frequencies[row["rsid"]] = sum(sum(p) for p in haps)/(2*len(haps))
    first,second = genotypes
    dosage_r = correlation([sum(p) for p in first],[sum(p) for p in second])
    hap_r = correlation([v for p in first for v in p],[v for p in second for v in p])
    return dosage_r,hap_r,frequencies,hashlib.sha256(panel).hexdigest(),membership


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    inputs = args.inputs.resolve()
    for name,(url,expected) in BOOKS.items():
        with (inputs/name).open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest() != expected:
                raise ValueError(f"Restore {name} from {url} and verify its SHA-256")
    out = args.out.resolve()
    out.mkdir()
    cache = out/"index-cache"
    cache.mkdir()
    subprocess.run(["Rscript","--vanilla",str(Path(__file__).with_name("p239_tables.R")),
                    str(inputs),str(out)],check=True)
    rows = [r for r in table(out/"candidates.tsv") if r["passes"] == "TRUE"]
    assert {r["rsid"] for r in rows} == {"rs964184","rs45611741","rs375425640"}
    check_generations()
    regions = [f"{r['chrom']}:{r['pos']}-{r['pos']}" for r in rows]
    finn = list(csv.DictReader(io.StringIO(query(cache,"-h",FINN,*regions)),delimiter="\t"))
    check_generations()
    excluded, matched, aligned, frequencies = {}, [], [], {}
    for r in rows:
        hits = [v for v in finn if v["#chrom"] == r["chrom"] and v["pos"] == r["pos"]
                and r["rsid"] in v["rsids"].split(",") and {v["ref"],v["alt"]} == {r["allele"],r["other"]}]
        if not hits:
            excluded[r["rsid"]] = "Absent from coordinate-, allele- and ID-matched FinnGen R12 NAFLD results"
            continue
        if len(hits) != 1:
            raise ValueError("Duplicate FinnGen allele match for "+r["rsid"])
        v = hits[0]
        sign = 1 if v["alt"] == r["allele"] else -1
        freq = float(v["af_alt"]) if sign == 1 else 1-float(v["af_alt"])
        source_freq = float(r["frequency"])
        palindromic = {r["allele"],r["other"]} in ({"C","G"},{"A","T"})
        if abs(freq-source_freq) > 0.12 or (palindromic and (0.3 <= freq <= 0.7 or abs(1-freq-source_freq) < 0.20)):
            raise ValueError("Unresolved allele orientation for "+r["rsid"])
        beta = float(r["beta"])
        se = abs(beta/NormalDist().inv_cdf(0.5 * 10**(-float(r["mlogp"]))))
        matched.append(r)
        frequencies[r["rsid"]] = freq
        aligned.append((r["rsid"],r["allele"],r["other"],beta,se,sign*float(v["beta"]),float(v["sebeta"])))
    assert {r["gene"] for r in matched} == {"APOC3"} and len(matched) == 2
    ids = [r["rsid"] for r in matched]
    dosage,hap,phase_freq,panel_sha,membership = get_ld(cache,matched)
    assert all(abs(phase_freq[r["rsid"]]-float(r["frequency"])) <= 0.12 for r in matched)
    write(out/"instruments.tsv",FIELDS,aligned)
    write(out/"signed-ld.tsv",["variant_id",*ids],[[ids[0],1,dosage],[ids[1],dosage,1]])
    write(out/"single.tsv",FIELDS,[max(aligned,key=lambda r: abs(r[3]/r[4]))])
    reported = table(out/"reported.tsv")
    assert len(reported) == 5 and len({r["Protein"] for r in reported}) == 3
    result = {"paper":"P239","reported":reported,"mvp_selected_variant_lookups":table(out/"mvp-lookup.tsv"),
              "candidate_signals":table(out/"candidates.tsv"),"finngen_exclusions":excluded,
              "aligned_variants":ids,"finngen_frequencies":frequencies,"phase3_EUR_n":503,"sample_membership":membership,
              "phase3_frequencies":phase_freq,"dosage_r":dosage,"haplotype_r":hap,
              "passes_dosage_r_squared_0_01":dosage**2 < 0.01,"phase3_panel_sha256":panel_sha,
              "phase3_vcf":VCF,"phase3_sample_panel":SAMPLES,"source_workbooks":BOOKS,
              "finngen_outcome":FINN,"finngen_generation":"1729594049383918","index_generation":"1729595077858412"}
    (out/"selection.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(f"{len(ids)} APOC3 instruments, signed dosage r {dosage:.8g}, signed haplotype r {hap:.8g}")


if __name__ == "__main__":
    main()
