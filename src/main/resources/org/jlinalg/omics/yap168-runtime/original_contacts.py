"""Call the entire unchanged deposited YAP module with actual dependencies."""
import argparse
import hashlib
import importlib.util
from pathlib import Path


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            value.update(block)
    return value.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--module", required=True, type=Path)
    parser.add_argument("--module-sha256", required=True)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--chromosome-sizes", required=True)
    parser.add_argument("--min-gap", required=True, type=int)
    args = parser.parse_args()
    if digest(args.module) != args.module_sha256:
        raise ValueError("Whole original contact module changed before execution")
    spec = importlib.util.spec_from_file_location("original_yap168_m3c", args.module)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if Path(module.generate_contacts.__code__.co_filename).resolve() != args.module.resolve():
        raise ValueError("Original contact function was not imported from the complete declared module")
    # A documented original API option retains both full source split tables.
    # It changes retention only; original names, anchors, Pandas and GNU-sort
    # semantics remain in the unmodified upstream module.
    module.generate_contacts(bam_path=args.bam, output_path=args.output,
                             chrom_size_path=args.chromosome_sizes,
                             min_gap=args.min_gap, keep_split_table=True)
    if digest(args.module) != args.module_sha256:
        raise ValueError("Whole original contact module changed during execution")


if __name__ == "__main__":
    main()
