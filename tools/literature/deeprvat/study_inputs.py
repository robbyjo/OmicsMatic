"""Check whether frozen model and annotation controls support an observed human scoring comparison."""
import argparse
import hashlib
import io
import json
import subprocess
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

import pyarrow.parquet as pq
import yaml


PANEL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
         "working/20220422_3202_phased_SNV_INDEL_SV/"
         "1kGP_high_coverage_Illumina.chr3.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
INDEX_SHA = "58c7e717b528b08d0072a590b0e2208dec998e38eb7427371826852c1cbc1cef"
VEP = "tests/annotations/test_data/merge_annotations/merge_annotations_small/input/test_vep.tsv"


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def audit(source_archive, models_archive, panel_index):
    with ZipFile(source_archive) as archive:
        cfg = yaml.safe_load(archive.read("example/config.yaml"))
    features = cfg["data"]["dataset_config"]["rare_embedding"]["config"]["annotations"]
    training = cfg["training_data"]["dataset_config"]["rare_embedding"]["config"]["annotations"]
    if training != features:
        raise ValueError("Released training and scoring feature order differs")
    if len(features) != 34 or len(set(features)) != 34:
        raise ValueError("Unexpected trained feature vector")
    complete = []
    controls = Counter()
    scanned = 0
    empty = []
    with ZipFile(source_archive) as archive:
        for member in archive.namelist():
            if not member.endswith(".parquet"):
                continue
            if archive.getinfo(member).file_size == 0:
                empty.append(member)
                continue
            with io.BytesIO(archive.read(member)) as source:
                meta = pq.ParquetFile(source)
                native_names = set(features).intersection(meta.schema_arrow.names)
                if len(native_names) == 34:
                    complete.append(member)
                if member.startswith("tests/annotations/"):
                    controls[len(native_names)] += 1
                scanned += 1
        if complete != ["example/annotations.parquet"]:
            raise ValueError("The complete author feature fixtures have changed")
        with io.BytesIO(archive.read(complete[0])) as source:
            alleles = pq.read_table(source,columns=["ref","alt"],use_threads=False)
            equal = sum(r==a for r,a in zip(alleles["ref"].to_pylist(),alleles["alt"].to_pylist()))
        # This original VEP control annotates actual coordinates. Check its one missense locus
        # against released site records before transferring any individual-level panel genotypes.
        vep = archive.read(VEP).decode().splitlines()
        if not any("110_GRCh38" in line for line in vep if line.startswith("##")):
            raise ValueError("Unexpected VEP assembly")
        coding = [line.split("\t") for line in vep if not line.startswith("#") and len(line.split("\t")) > 6
                  and "missense_variant" in line.split("\t")[6].split(",")]
        if len(coding) != 1 or coding[0][1:3] != ["3:13336897","A"]:
            raise ValueError("Unexpected missense control")
    if sha256(panel_index) != INDEX_SHA:
        raise ValueError("Unexpected 1000 Genomes release index")
    remote = f"{PANEL}##idx##{panel_index.resolve()}"
    records = subprocess.check_output(["bcftools","query","-r","chr3:13336697-13337097","-f","%POS\\n",remote],text=True)
    positions = list(map(int,records.splitlines()))
    if not positions:
        raise ValueError("Expected nonempty interval around the target coordinate")
    return {
        "source_archive_sha256":sha256(source_archive), "models_archive_sha256":sha256(models_archive),
        "parquet_files_scanned":scanned, "empty_parquet_placeholders":empty, "trained_features":len(features),
        "complete_model_schema_files":complete, "published_example_records":alleles.num_rows,
        "published_example_ref_equals_alt":equal, "fixture_disclosure":"https://deeprvat.readthedocs.io/en/latest/quickstart.html",
        "best_literal_trained_feature_coverage_in_annotation_test_tables":max(controls),
        "test_scope":"Intermediate products may have upstream field names, simplified plugins and independently fitted PCA. Column coverage alone does not establish study-equivalent values.",
        "original_vep_control":VEP,"original_vep_missense_rows":len(coding),
        "expanded_1000_genomes_panel":PANEL, "tabix_index_sha256":INDEX_SHA,
        "checked_region":"chr3:13336697-13337097","reference_sites_in_interval":len(positions),
        "reference_sites_at_missense_coordinate":positions.count(13336897),
        "human_participant_scores_recomputed":False,
        "outcome":"No complete observed cohort annotation matrix was identified. The source fixture is randomized. The allele of the VEP coding control has no record in the checked public release."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("software_zip",type=Path)
    parser.add_argument("model_zip",type=Path)
    parser.add_argument("panel_index",type=Path)
    parser.add_argument("receipt",type=Path)
    args=parser.parse_args()
    result=audit(args.software_zip,args.model_zip,args.panel_index)
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
