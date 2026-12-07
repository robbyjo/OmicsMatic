"""Verify and store only public source objects in the approved academic reference prefix."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference_gcs import mirror

SOURCE_COMMIT = "fc038fbbd3585838091960f8e5a878d069ca0572"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/haplogrep2/original-v1/"
LOCK = {
  "ALL.chrMT.phase1_samtools_si.20101123.snps.low_coverage.genotypes.vcf.gz": [
    96257,
    "b8cc160ad15c26be97115445c59569ead6f94c077bc1eec9b1adaec9b61eb1ce"
  ],
  "HaploGrep2-primary.xml": [
    78337,
    "84dba356e346820c04773c2606d0f8dfc93982540b17b8b276b0c48225f2e00b"
  ],
  "HaploGrep2-supplement.pdf": [
    767923,
    "0d254c28fd734e22ce4e7701659c96974564be4d6a6ba732766fb421a67d44a3"
  ],
  "LICENSE": [
    1077,
    "c45bc8f5312a08b68fd3a358c00a283e2727a39ea480d67b11b86cdc7b5a5e73"
  ],
  "haplogrep-2.1.25.jar": [
    6600201,
    "0197ab269bb1cb12cf033c05c8770900b73cc400a3c93573049641d7e5153ad1"
  ],
  "haplogrep-2.4.0.zip": [
    7735870,
    "22b8d4609ef7aa3a42dc7e2f3baab5278c3e58ed6b300e85ff4f9234b607e82e"
  ],
  "independent-1000G-S1.xlsx": [
    117654,
    "3d445ddc4d6b5f06f84fb1150ef9ba1d1019c6d9b8f6da4fd4b60d5fbf13c349"
  ],
  "independent-1000G-paper.xml": [
    146810,
    "11a5726ad8d3875aed6f9755836edaed1fee2c0ee4535d316bf9bb2aa843bb6d"
  ],
  "src/test/java/genepi/haplogrep/HaplogrepCmdTest.java": [
    9230,
    "26d5f49e36d25fce22f39523eeb2909e65f648191c114c958adf814c2a5d92a2"
  ],
  "test-data/fasta/AY195749.fasta": [
    16569,
    "843c113e67fa1fa2c2f03f5ad05c60d4293717c73d31277dc4a197abca536691"
  ],
  "test-data/fasta/phylotree/Accessions.txt": [
    74082,
    "f1f6c7e20945bce536c5b08a8ee42c2faff289bff00fbb01691a026421cb5e97"
  ],
  "test-data/fasta/phylotree/README.md": [
    383,
    "c57d4cca649b3832061be4a8500c12a60deafd11296bd2f19f4a8e224f25bcbf"
  ],
  "test-data/h100/H100.fasta": [
    16879,
    "4c1e6e35e424ba09e7d849a81d69408d9e87d00ca57f9d1f1147b3975926ecd2"
  ],
  "test-data/h100.hsd.txt": [
    145,
    "5f09cc426584e416b94163c01e0522bba999c0ad46278dc196f347933f1de2ba"
  ],
  "test-data/hsd/Finetuning_TableS2.hsd": [
    1554308,
    "6a08e5cd7b76f81ca7afcb754e0a210cc85fe7f5c4898e2e4b7e6c6ee86e2785"
  ],
  "test-data/hsd/Phylotree17.hsd": [
    1570607,
    "7ca08252bbb56b923051d67b9320aa9a70e93c360a093d6d71403f83b024e390"
  ],
  "test-data/vcf/ALL.chrMT.phase1.vcf.gz": [
    96350,
    "60aa4086d6aee9ca2eac78fa09bbe0c9cb3d3e6cd45ec945f139dec5c1521dcb"
  ],
  "test-data/vcf/HG00097.vcf": [
    126928,
    "3203923e37237b0c229403e3c57a5e1dd2faff2dbec8129d624172853564c199"
  ],
  "haplogrep-2.1.16.jar": [
    6255579,
    "424d17c0e6e9ab4348d06293053a7edfacd24a606790b8badd1391408c48998e"
  ]
}
RAW = "https://raw.githubusercontent.com/seppinho/haplogrep-cmd/" + SOURCE_COMMIT + "/"
METHOD = "https://pmc-oa-opendata.s3.amazonaws.com/PMC4987869.1/"
OTHER = "https://pmc-oa-opendata.s3.amazonaws.com/PMC4083402.1/"
RELEASE = "https://github.com/seppinho/haplogrep-cmd/releases/download/"
SPECIAL = {
    "haplogrep-2.1.16.jar": (RELEASE+"v2.1.16/haplogrep-2.1.16.jar", "Original upstream distribution; MIT notice and bundled dependency notices."),
    "haplogrep-2.1.25.jar": (RELEASE+"2.1.25/haplogrep-2.1.25.jar", "Original upstream distribution; MIT notice and bundled dependency notices."),
    "haplogrep-2.4.0.zip": (RELEASE+"v2.4.0/haplogrep.zip", "Original upstream distribution; MIT notice and bundled dependency notices."),
    "independent-1000G-S1.xlsx": (OTHER+"1471-2164-15-S3-S2-S1.xlsx", "Diroma et al. 2014, CC BY 2.0."),
    "independent-1000G-paper.xml": (OTHER+"PMC4083402.1.xml", "Diroma et al. 2014, CC BY 2.0."),
    "HaploGrep2-primary.xml": (METHOD+"PMC4987869.1.xml", "Weissensteiner et al. 2016, CC BY-NC 4.0; academic reference."),
    "HaploGrep2-supplement.pdf": (METHOD+"supp_gkw233_HaploGrep2-SupplementalMaterial.pdf", "Weissensteiner et al. 2016, CC BY-NC 4.0; academic reference."),
}
ARCHIVE_VCF = "ALL.chrMT.phase1_samtools_si.20101123.snps.low_coverage.genotypes.vcf.gz"
SPECIAL[ARCHIVE_VCF] = ("https://1000genomes.s3.amazonaws.com/phase1/analysis_results/integrated_call_sets/"+ARCHIVE_VCF,
                        "International Genome Sample Resource, public Phase 1 1000 Genomes data release.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("originals", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    with zipfile.ZipFile(args.originals/"haplogrep-2.4.0.zip") as z:
        jar = z.read("haplogrep.jar")
        assert hashlib.sha256(jar).hexdigest() == "f11bddf6f2ca792663f82b84268a19bf071c07d64b41a4a4eda2cb2099f1326b"
    def one(name):
        size, sha = LOCK[name]
        url, license = SPECIAL.get(name, (RAW+name, "Original HaploGrep test/reference distribution (MIT); retain original authorship and source data terms."))
        with tempfile.TemporaryDirectory() as t:
            lock = Path(t)/"lock.json"
            lock.write_text(json.dumps(dict(gcs_bundle_prefix=PREFIX, files={name:dict(bytes=size,sha256=sha,source_url=url)})))
            out = mirror(args.originals,lock,Path(t)/"verified.json",PREFIX,20_000_000)
        d = out["files"][name]
        return dict(name=name, **d, license=license, restore=["gcloud","storage","cp",d["uri"]+"#"+d["generation"],name])
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        objects = list(pool.map(one, sorted(LOCK)))
    doc=dict(status="PASS", source_commit=SOURCE_COMMIT, objects=objects,
             original_bytes=sum(x["bytes"] for x in objects), all_full_generations_verified=True,
             archive_members=[dict(archive="haplogrep-2.4.0.zip",name="haplogrep.jar",bytes=len(jar),sha256=hashlib.sha256(jar).hexdigest())],
             publication_scope="Immutable public originals in the academic research reference store. Honor article-specific licenses, including noncommercial-use terms. No derived participant-level results uploaded.")
    with args.output.open("x") as f: f.write(json.dumps(doc,indent=2)+"\n")


if __name__ == "__main__":
    main()
