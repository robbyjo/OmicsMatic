"""Read public release and license metadata for FragPipe and MSFragger. No registration or software download."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
from html.parser import HTMLParser
import json
from pathlib import Path
import re
from urllib.request import urlopen


GITHUB = "https://api.github.com/repos/Nesvilab/"
RAW = "https://raw.githubusercontent.com/Nesvilab/"
FORM = "https://msfragger-upgrader.nesvilab.org/upgrader/"


def get(url):
    with urlopen(url, timeout=60) as response:
        return response.read()


class DownloadForm(HTMLParser):
    def __init__(self):
        super().__init__()
        self.fields = []
        self.selected = []
    def handle_starttag(self, tag, attrs):
        if tag != "input":
            return
        field = dict(attrs)
        if "required" in field:
            self.fields.append(field.get("name"))
        if field.get("name") == "download" and "checked" in field:
            self.selected.append(field["value"])


def audit():
    fg = json.loads(get(GITHUB + "MSFragger/commits/HEAD"))["sha"]
    tree = json.loads(get(GITHUB + "MSFragger/git/trees/" + fg + "?recursive=1"))
    if tree["truncated"]:
        raise ValueError("Incomplete MSFragger repository tree.")
    files = [r["path"] for r in tree["tree"] if r["type"] == "blob"]
    changelog = get(RAW + "MSFragger/" + fg + "/CHANGELOG.md").decode()
    latest = re.search(r"^## ([\d.]+) - (\d{4}-\d\d-\d\d)", changelog, re.M)
    form = DownloadForm()
    form.feed(get(FORM).decode())
    if not latest or form.selected != ["Release " + latest[1] + "$zip"]:
        raise ValueError("Changelog and current academic download offer differ. Review the release manually.")
    fp = json.loads(get(GITHUB + "FragPipe/releases/latest"))
    tag = fp["tag_name"]
    tag_ref = json.loads(get(GITHUB+"FragPipe/git/ref/tags/"+tag))["object"]
    if tag_ref["type"] == "tag":
        tag_ref = json.loads(get(tag_ref["url"]))["object"]
    wrapper = RAW+"FragPipe/"+tag_ref["sha"]+"/FragPipe-GUI/src/main/java/org/nesvilab/fragpipe/Fragpipe.java"
    source = get(wrapper)
    if b"GNU General Public License" not in source or b"any later version" not in source:
        raise ValueError("Review updated FragPipe GUI license header.")
    license_sources = {"Michigan_academic_suite":"LICENSE-ACADEMIC.pdf",
                       "Thermo_RawFileReader":"RawFileRdr_License_Agreement_RevA.pdf",
                       "Bruker_TDF_SDK":"EULA%20TDF-SDK.pdf"}
    terms = {}
    for kind,file in license_sources.items():
        url = FORM+file
        pdf = get(url)
        if not pdf.startswith(b"%PDF"):
            raise ValueError("Unexpected official license file.")
        terms[kind] = dict(url=url, bytes=len(pdf), sha256=sha256(pdf).hexdigest())
    return dict(checked_utc=datetime.now(timezone.utc).isoformat(),
        MSFragger=dict(release=latest[1], released=latest[2], commit=fg, changelog=RAW+"MSFragger/"+fg+"/CHANGELOG.md",
                       repository_paths=files, official_artifact="Externally distributed proprietary Java archive.",
                       license_scope="University of Michigan no-cost non-transferable departmental academic research or educational license; excludes commercial work and unauthorized redistribution. Scientific publications must acknowledge the software. Additional third-party terms apply.",
                       download_form=FORM, required_form_fields=form.fields, terms=terms,
                       runtime_status="SKIPPED: a licensed local runtime was not available in the reviewed workspace and authorized host.",
                       user_action="Provide the path to an existing licensed private installation, or use the official registration form under the institution's authority."),
        FragPipe=dict(release=tag, release_page=fp["html_url"], published=fp["published_at"], commit=tag_ref["sha"],
                      wrapper_source=wrapper, wrapper_source_sha256=sha256(source).hexdigest(),
                      wrapper_license="GPL-3.0-or-later in the GUI Java source header",
                      component_license=RAW+"FragPipe/"+tag_ref["sha"]+"/LICENSE",
                      component_register=RAW+"FragPipe/"+tag_ref["sha"]+"/FRAGPIPE-THIRD-PARTY-LICENSES.txt"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a new receipt.")
    record=audit()
    with args.receipt.open("x",encoding="utf-8",newline="\n") as out:
        json.dump(record,out,indent=2)
        out.write("\n")
