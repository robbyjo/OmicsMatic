"""Store the public LI-COR worked inputs privately and hash the complete pinned generations."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/image-studio/tutorial-v1/"
PDF = "https://newcore.nhri.edu.tw/en/wp-content/uploads/2023/05/LI-COR-Odyssey-Classic-IS-5-%E4%B8%AD%E6%96%87%E6%93%8D%E4%BD%9C%E8%AA%AA%E6%98%8E.pdf"
SOURCES = {
    "tutorial-images.zip": ("6e80581c66449c9d604341fe2e9de009a9c1cd9b03944dde1295610ab2e2eee0",
                            "https://app.box.com/shared/static/n5ajzrp1maop1812ib2outjlk3enhjqa.zip",
                            "LI-COR Image Studio 5.x CLX tutorial image files, public support resource 320."),
    "western-bands-table.gif": ("acead0dc02a51bb48de35b4f978f2d845e9de297b184ab90ac96ca7cae648fb8",
                               "https://www.licorbio.com/support/Resources/Images/software/image_studio/western_bands_data_table.gif",
                               "LI-COR Image Studio help, Reference, Band Normalization, Western Bands table."),
    "manual.pdf": ("5ceb521d949f3c0a39e6fbe99ba25ca75a57c00d087925cb61bfa8799631bc2f", PDF,
                   "Odyssey Classic Image Studio V5.x user guide hosted by the National Health Research Institutes. PDF page 25, printed page 24.")
}


def pin_references(stage, helper_file):
    spec = importlib.util.spec_from_file_location("ciri_refs", helper_file)
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    objects = []
    for name, (expected, source, credit) in SOURCES.items():
        with (stage / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError("Reference bytes differ for " + name)
        objects.append(helper.pin(helper.session(), stage, PREFIX + name, name, source, credit))
    return dict(status="PASS", objects=objects, reference_type="Private unchanged vendor tutorial and worked published examples.",
                vendor_listing="https://www.licorbio.com/api/resources?name=image-studio-5.x-clx",
                restore="Run each generation-specific gcloud storage cp command and verify byte count and SHA-256. The tutorial TIFF and saved .txt files can then be extracted from the 0010000_01 directory of tutorial-images.zip.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path)
    parser.add_argument("helper", type=Path, help="tools/literature/ciri/study_references.py")
    args = parser.parse_args()
    print(json.dumps(pin_references(args.stage, args.helper), indent=2))
