"""Create the chromosome 3 input with the published ancIBD 0.5 unit-test settings."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess

from ancIBD.IO.prepare_h5 import vcf_to_1240K_hdf


FILES = {
    "data/vcf.raw/example_hazelton_chr3.vcf.gz": "44cb1150ea05fbe835e9397a5a93745a3bf37082759dd325e61c4ee97c6470b3",
    "data/filters/snps_bcftools_ch3.csv": "5b6b73808bdc66ab74ade3de9e7a742cbcca49e345c8be4a1cc9ed58f815b4f8",
    "data/map/v51.1_1240k.snp": "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf",
    "data/afs/v51.1_1240k_AF_ch3.tsv": "9006eec00409d99cc0b9dc17a2a408adc7f7954cf5ca71d401d09fbf0e806700",
}


def prepare(root):
    if subprocess.check_output(["bcftools", "--version"], text=True).splitlines()[0] != "bcftools 1.14":
        raise ValueError("Put bcftools 1.14 on PATH before running the original control.")
    inputs = [root / name for name in FILES]
    for path, expected in zip(inputs, FILES.values()):
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("Reference checksum mismatch for " + path.name)
    output = root / "vignette.ch3.h5"
    if output.exists() or (root / "vignette.ch3.vcf").exists():
        raise FileExistsError("Select a new output directory.")
    vcf_to_1240K_hdf(in_vcf_path=str(inputs[0]), path_vcf=str(root / "vignette.ch3.vcf"),
                     path_h5=str(output), marker_path=str(inputs[1]), map_path=str(inputs[2]),
                     af_path=str(inputs[3]), col_sample_af="", buffer_size=20000,
                     chunk_width=8, chunk_length=20000, ch=3)
    if not output.is_file():
        raise RuntimeError("No original HDF5 output was produced.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Directory with the four checked original vignette members")
    prepare(parser.parse_args().root.resolve())
