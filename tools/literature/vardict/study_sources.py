"""Verify immutable original VarDict study resources in memory. Read only Table 3's column names."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from io import BytesIO
import json
from pathlib import Path
from urllib.request import Request, urlopen

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "docs/literature/vardict/STUDY-SOURCES.json"
RAW = "https://raw.githubusercontent.com/"
DU = "src/duplex_nf/DuplexPipe/"
P036 = RAW + "oriolpich/normal_tissues_nature_2025/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/"
MOUSE = RAW + "crukci-bioinformatics/ampliconseq/48e81e68c12eac2e161b5fda80a6fbfed77eb709/"
PERL = RAW + "AstraZeneca-NGS/VarDict/009e017d90b25e497ddd50645dc4fa27c484a193/"
P056 = RAW + "fcLourenco/ENU_mutagenesis_decay_driver_mutations/2dddfc4f3da6a553f26e5d65b44784e394f89aef/"
S3 = "https://pmc-oa-opendata.s3.amazonaws.com/"
URLS = {f"P036/{name}": P036 + name for name in (
    DU+"modules/vardict.nf", DU+"modules/preprocessing.nf", DU+"modules/postcalling.nf",
    DU+"subworkflows/variant_calling.nf", DU+"workflows/duplex.nf", DU+"bin/teststrandbias.R",
    DU+"bin/var2vcf_valid.pl", "src/preprocessing/README.md", "src/preprocessing/qc_mutations.py",
    "src/preprocessing/parse_raw_calling.py")}
URLS.update({f"Ampliconseq/{name}": MOUSE + name for name in (
    "README.md", "ampliconseq.nf", "docker/conda.yml", "nextflow.config", "bin/apply_background_noise_filters.R")})
URLS.update({f"VarDict_scripts/{name}": PERL + name for name in ("teststrandbias.R", "var2vcf_valid.pl")})
URLS.update({
    "P056/hybrid_capture_readme": P056 + "Hyb_capture_variant_calling/readme_variant_calling.md",
    "P036/reporting_summary": S3 + "PMC13190248.1/41586_2025_9792_MOESM2_ESM.pdf",
    "P036/supplementary_workbook": S3 + "PMC13190248.1/41586_2025_9792_MOESM3_ESM.xlsx",
    "P056/reporting_summary": S3 + "PMC12804087.1/41586_2025_9762_MOESM2_ESM.pdf",
    "P165/reporting_summary": S3 + "PMC13447109.1/41588_2026_2673_MOESM2_ESM.pdf",
})


def fetch(url):
    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic study source verification"}), timeout=120) as response:
        return response.read()


def evidence():
    with ThreadPoolExecutor(max_workers=6) as pool:
        contents = dict(zip(URLS, pool.map(fetch, URLS.values())))
    files = {key: dict(url=url, bytes=len(contents[key]), sha256=hashlib.sha256(contents[key]).hexdigest())
             for key, url in URLS.items()}
    modules = {"vardict-java=1.8.3": "vardict", "fgbio=2.2.1": "preprocessing",
               "mosdepth=0.3.5": "preprocessing", "sambamba=1.0": "preprocessing",
               "bcftools=1.18": "postcalling", "ensembl-vep=109": "postcalling"}
    executed = {
        "vardict-java=1.8.3": ("vardict-java -N",),
        "fgbio=2.2.1": ("fgbio ",),
        "mosdepth=0.3.5": ("mosdepth --threads",),
        "sambamba=1.0": ("sambamba sort ", "sambamba index ", "sambamba flagstat "),
        "bcftools=1.18": ("bcftools norm ",),
        "ensembl-vep=109": ("vep  --species homo_sapiens",),
    }
    pins = {}
    for text, module in modules.items():
        key = "P036/"+DU+"modules/"+module+".nf"
        lines = contents[key].decode().splitlines()
        matches = [j for j, line in enumerate(lines, 1) if text in line]
        if not matches:
            raise ValueError("Missing dependency pin: "+text)
        commands = {}
        for prefix in executed[text]:
            indices = [j for j, line in enumerate(lines, 1) if line.lstrip().startswith(prefix)]
            if not indices:
                raise ValueError("Missing executable workflow command: "+prefix)
            commands[prefix.strip()] = indices
        pins[text] = dict(source=key, lines=matches, executable_command_lines=commands)
    if b"vardict-java=1.8.3" not in contents["Ampliconseq/docker/conda.yml"]:
        raise ValueError("Mouse release environment changed")
    helpers = {}
    for name in ("teststrandbias.R", "var2vcf_valid.pl"):
        original, study = contents["VarDict_scripts/"+name], contents["P036/"+DU+"bin/"+name]
        nonempty = lambda b: [line for line in b.splitlines() if line.strip()]
        helpers[name] = dict(byte_identical=original == study, nonblank_lines_equal=nonempty(original) == nonempty(study))
        if not helpers[name]["nonblank_lines_equal"]:
            raise ValueError("Study postprocessor differs from tagged release: "+name)
    workbook = load_workbook(BytesIO(contents["P036/supplementary_workbook"]), read_only=True, data_only=True)
    try:
        name = next(s for s in workbook.sheetnames if s.strip().lower() == "supplementary table 3")
        sheet = workbook[name]
        header = next(tuple(c for c in r if c is not None) for r in sheet.iter_rows(max_row=12, values_only=True)
                      if "CHROM" in r and "POS" in r and "REF" in r and "ALT" in r)
    finally:
        workbook.close()
    absent = [field for field in ("MSI", "NM", "FRACTION_N", "CLASS_COVERAGE", "DEPTH", "ID", "MUT_ID") if field not in header]
    if len(absent) != 7 or header.count("TYPE") != 2:
        raise ValueError("Released table's filter-input schema changed")
    return dict(files=files, P036_dependency_pins=pins, P036_converter_comparison=helpers,
                P036_final_table=dict(sheet=name, columns=header, duplicate_header="TYPE", absent_filter_fields=absent,
                availability="Postfilter calls; rejected rows and the raw combined input to qc_mutations.py are unavailable."),
                P056_ampliconseq_release="Tag 1.0 provides a reproducible comparison; the paper does not identify its checkout.",
                P165_ampliconseq_release="The reported URL omits a commit or historical VarDict edition.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write the public source inventory and column names only.")
    args = parser.parse_args()
    result = (json.dumps(evidence(), indent=2, ensure_ascii=False)+"\n").encode()
    if args.write:
        OUT.write_bytes(result)
    elif OUT.read_bytes() != result:
        raise SystemExit("Public sources differ from the checked inventory")
    print("Verified immutable study sources, software pins, helper scripts and final table schema.")
