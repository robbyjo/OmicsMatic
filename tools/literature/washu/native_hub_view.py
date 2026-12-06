#!/usr/bin/env python3
"""Replay the P126 tissue locus with prepared indices and inspect the standalone state viewer in Chromium."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

from playwright.sync_api import sync_playwright


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def tabix(track, region):
    return subprocess.check_output(["tabix", str(track), region]).splitlines(keepends=True)


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "study", "refs", "browser", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    inputs = args.out / "inputs"
    inputs.mkdir()
    source_hub = json.loads((args.study / "hub.json").read_text())
    loci = args.study / "loci.bed"
    ranges = [line.split("\t") for line in loci.read_text().splitlines()]
    regions = [f"{chrom}:{int(lo)+1}-{hi}" for chrom,lo,hi,_ in ranges]
    assert len(source_hub)==127 and len(ranges)==3
    widest = max(zip(ranges,regions), key=lambda item: int(item[0][2])-int(item[0][1]))[1]
    local_hub = []
    originals = []
    for track in source_hub:
        path = args.refs / Path(track["url"]).name
        originals.append(path)
        filename = track["name"] + ".bed"
        (inputs / filename).write_bytes(b"".join(reversed(tabix(path, widest))))
        local_hub.append({**{k:v for k,v in track.items() if k!="url"}, "filename":filename})
    hub_path = inputs / "hub.json"
    hub_path.write_text(json.dumps(local_hub))
    cmd = ["java","-XX:ActiveProcessorCount=2","-Xmx2g","-jar",str(args.jar),"washu"]
    prepared = args.out / "prepared"
    subprocess.run([*cmd,"prepare-hub","--genome","hg38","--tracks",str(hub_path),"--out",str(prepared)], check=True)
    hub = prepared / "hub.config.json"
    products = json.loads(hub.read_text())
    assert len(products)==len(source_hub)
    physical = 0
    for i,(before,after) in enumerate(zip(local_hub,products)):
        for key in ("name","type","options"):
            assert before[key]==after[key]
        for region in regions:
            expected = tabix(originals[i], region)
            assert expected==tabix(prepared/after["filename"], region)
            physical += len(expected)
    viewed = args.out / "view"
    markers = inputs / "markers.bed"
    markers.write_text("\t".join(ranges[0])+"\n")
    subprocess.run([*cmd,"states","--genome","hg38","--tracks",str(hub),"--loci",str(loci),
                    "--markers",str(markers),"--out",str(viewed)], check=True)
    for filename in ("states.tsv","coverage.tsv"):
        assert digest(viewed/filename)==digest(args.study/"native"/filename)
    states = table(viewed/"states.tsv")
    expected_counts = [sum(r["query_id"]==q[3] for r in states) for q in ranges]
    errors, network = [], []
    with sync_playwright() as driver:
        browser = driver.chromium.launch(executable_path=str(args.browser), args=["--no-sandbox"])
        page = browser.new_page(viewport={"width":1200,"height":800})
        page.on("pageerror", lambda e:errors.append(str(e)))
        page.on("request", lambda req: network.append(req.url) if req.url.startswith(("http:","https:")) else None)
        page.goto((viewed/"view.html").resolve().as_uri())
        assert page.locator("#genome").inner_text()=="hg38"
        assert page.locator("#locus option").count()==3
        page.locator("summary").click()
        for i,(_,_,_,qid) in enumerate(ranges):
            page.select_option("#locus", index=i)
            assert f"127 tracks · {expected_counts[i]} visible features" in page.locator("#position").inner_text()
            assert page.locator("#rows tr").count()==min(100,expected_counts[i])
        page.click("#next")
        assert page.locator("#pageStatus").inner_text().startswith("101–")
        page.click("#prev")
        start = page.locator("#position").inner_text()
        page.click("#in")
        zoom = page.locator("#position").inner_text()
        page.click("#left")
        assert page.locator("#position").inner_text()!=zoom and zoom!=start
        page.click("#right")
        page.click("#reset")
        assert page.locator("#position").inner_text()==start
        page.select_option("#locus", index=0)
        checked = {}
        for eid in ("E026","E049","E025","E023"):
            row, = [r for r in states if r["query_id"]==ranges[0][3] and r["track"]==eid]
            page.fill("#filter",eid)
            assert page.locator("#rows tr td").all_text_contents()==[
                eid,row["state_name"],row["chrom"],row["feature_start"],row["feature_end"]]
            rgba = page.locator("#bands").evaluate("""canvas => {
                const dpr = canvas.height / parseInt(canvas.style.height);
                return [...canvas.getContext('2d').getImageData(Math.floor(.7*canvas.width), Math.floor(46*dpr), 1, 1).data];
            }""")
            # The one-base SNP marker fills its full span at this zoom with a 7% black overlay.
            color = row["color"]
            rgb = [int(color[x:x+2],16) for x in (1,3,5)]
            assert rgba[3]==255 and all(abs(a-.93*b)<2 for a,b in zip(rgba,rgb)), (eid,rgba,rgb)
            box = page.locator("#bands").bounding_box()
            page.mouse.move(box["x"]+box["width"]*.7,box["y"]+48)
            assert row["state_name"] in page.locator("#readout").inner_text()
            checked[eid] = {"state":row["state"],"name":row["state_name"],"color":color,"pixel_rgba":rgba}
        page.fill("#filter","unlisted-tissue")
        assert page.locator("#pageStatus").inner_text()=="No overlapping features"
        page.set_viewport_size({"width":540,"height":720})
        page.fill("#filter","E026")
        assert "1 tracks" in page.locator("#position").inner_text() and page.locator("#rows tr").count()==1
        assert not errors and not network, (errors,network)
        chromium = browser.version
        browser.close()
    result = dict(status="PASS",study="P126",tool="prepare-hub and states",jar_sha256=digest(args.jar),
                  prepared_tracks=len(products),htslib_region_comparisons=len(regions)*len(products),
                  physical_records_compared=physical,source_scope="Three nested queries centered on the reported SNP; input rows reversed before rebuilding indices.",
                  state_table_sha256=digest(viewed/"states.tsv"),coverage_table_sha256=digest(viewed/"coverage.tsv"),
                  loci=[r[3] for r in ranges],visible_features=expected_counts,marker="rs147287548",
                  chromium=chromium,verified_palette_and_tooltips=checked,unexpected_network_requests=network,page_errors=errors,
                  interactions=["locus selection","pagination","zoom","pan","reset","track search","empty filter","viewport resize"])
    (args.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
