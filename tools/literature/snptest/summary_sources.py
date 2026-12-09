"""Stream P107 summary statistics and retain original rows at the paper's lead positions."""
import argparse
import concurrent.futures
import gzip
import hashlib
import io
import http.client
import time
import json
import re
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path


BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90861001-GCST90862000"
MD5 = {
    "GCST90861026": "eee3e268b45dd1f2509fffa55f32604f",
    "GCST90861027": "7e5e7c3bb65de16091ec7383b9f7f28f",
    "GCST90861028": "20e63268feaae08ffd33dc4bfb75b461",
    "GCST90861029": "e1f6bd5488cc54caaaa939d8d0f1f0ea",
    "GCST90861030": "d6b245cd483b24feb4dcae74bcf2cc3f",
    "GCST90861031": "669634bfc3cd678b2586877c57ba02a9",
}


def read_article(path):
    with gzip.open(path, "rb") as handle:
        article = handle.read()
    root = ET.fromstring(article)
    ids = [i.text for i in root.findall(".//article-id[@pub-id-type='doi']")]
    if "10.1038/s41588-026-02713-9" not in ids:
        raise ValueError("Expected P107 article XML")
    tables = {}
    for table in root.findall(".//table-wrap"):
        label = table.findtext("label")
        if label in ("Table 1", "Table 2"):
            rows = [[" ".join("".join(cell.itertext()).split()) for cell in row]
                    for row in table.findall(".//tbody/tr")]
            tables[label] = rows
    if [len(tables[label]) for label in ("Table 1","Table 2")] != [30,28]:
        raise ValueError("Unexpected P107 publication tables")
    return tables, hashlib.sha256(article).hexdigest()


def coordinates(tables):
    positions = {}
    for table in tables.values():
        for row in table:
            chrom, pos, ref, effect = row[0].replace(" ", "").replace(",", "").split(":")
            chrom = chrom.removeprefix("Chr")
            positions.setdefault(chrom.encode(), set()).add(pos.encode())
    return positions


class RangedReader:
    """Hold one verified HTTP range in memory and retry individual interrupted reads."""
    def __init__(self, url, length):
        self.url = url
        self.length = length
        self.next_byte = 0
        self.remaining = memoryview(b"")

    def readinto(self, buffer):
        if not self.remaining and self.next_byte < self.length:
            start = self.next_byte
            end = min(start + 8*1024*1024, self.length)-1
            for attempt in range(5):
                try:
                    request = urllib.request.Request(self.url, headers={
                        "User-Agent":"OmicsMatic publication validation","Range":f"bytes={start}-{end}"})
                    with urllib.request.urlopen(request,timeout=90) as response:
                        if response.status!=206 or response.headers.get("Content-Range")!=f"bytes {start}-{end}/{self.length}":
                            raise ValueError(f"Unexpected byte range for {self.url}")
                        data = response.read()
                    if len(data)!=end-start+1:
                        raise EOFError("Incomplete HTTP range")
                    self.remaining = memoryview(data)
                    self.next_byte = end+1
                    break
                except (urllib.error.URLError,http.client.HTTPException,TimeoutError,EOFError,ConnectionError):
                    if attempt==4:
                        raise
                    time.sleep(2*(attempt+1))
        count = min(len(buffer),len(self.remaining))
        buffer[:count] = self.remaining[:count]
        self.remaining = self.remaining[count:]
        return count


class DigestReader(io.RawIOBase):
    def __init__(self, stream):
        super().__init__()
        self.stream = stream
        self.md5 = hashlib.md5()
        self.sha256 = hashlib.sha256()
        self.nbytes = 0

    def readable(self):
        return True

    def readinto(self, buffer):
        count = self.stream.readinto(buffer)
        if count:
            part = memoryview(buffer)[:count]
            self.md5.update(part)
            self.sha256.update(part)
            self.nbytes += count
        return count


def download(accession, positions, out):
    url = f"{BASE}/{accession}/{accession}.tsv.gz"
    def fetch(uri):
        return urllib.request.urlopen(urllib.request.Request(uri, headers={
            "User-Agent": "OmicsMatic publication validation"}), timeout=180)
    with fetch(url + "-meta.yaml") as handle:
        metadata = handle.read()
    yaml = metadata.decode()
    expected = re.search(r"(?m)^data_file_md5sum:\s*(\w+)", yaml).group(1)
    if expected != MD5[accession] or "genome_assembly: GRCh38" not in yaml:
        raise ValueError(f"Study release or genome build changed for {accession}")
    count = 0
    selected = []
    request = urllib.request.Request(url, method="HEAD", headers={"User-Agent":"OmicsMatic publication validation"})
    with urllib.request.urlopen(request,timeout=90) as response:
        length = int(response.headers["Content-Length"])
    source = DigestReader(RangedReader(url,length))
    with io.BufferedReader(source, buffer_size=1024*1024) as buff:
        with gzip.GzipFile(fileobj=buff) as decoded:
            header = decoded.readline()
            if not header.startswith(b"chromosome\tbase_pair_location\teffect_allele\tother_allele\t"):
                raise ValueError(f"Unexpected header in {accession}")
            for row in decoded:
                count += 1
                chrom, pos, _ = row.split(b"\t", 2)
                if chrom in positions and pos in positions[chrom]:
                    selected.append(row)
    if source.md5.hexdigest() != expected or length != source.nbytes or not selected:
        raise ValueError(f"Incomplete or invalid summary statistics for {accession}")
    subset = header + b"".join(selected)
    (out / f"{accession}.leads.tsv").write_bytes(subset)
    (out / f"{accession}.yaml").write_bytes(metadata)
    return {"accession": accession, "source": url, "source_bytes":length,
            "source_md5":expected,"source_sha256":source.sha256.hexdigest(),
            "source_rows":count,"selected_rows":len(selected),
            "subset_sha256":hashlib.sha256(subset).hexdigest(),
            "metadata_sha256":hashlib.sha256(metadata).hexdigest()}


def verified_download(accession, positions, out, article_hash):
    receipt = out / (accession + ".json")
    if receipt.exists():
        record = json.loads(receipt.read_bytes())
        valid_source = record["source_md5"] == MD5[accession] and record["article_xml_sha256"] == article_hash
        for suffix, key in ((".leads.tsv","subset_sha256"),(".yaml","metadata_sha256")):
            valid_source = valid_source and hashlib.sha256((out/(accession+suffix)).read_bytes()).hexdigest() == record[key]
        if not valid_source:
            raise ValueError(f"Invalid saved extraction for {accession}; choose a new directory")
        return record
    for attempt in range(4):
        try:
            record = download(accession, positions, out)
            break
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, EOFError, ConnectionError):
            if attempt == 3:
                raise
            time.sleep(3*(attempt+1))
    record["article_xml_sha256"] = article_hash
    partial = receipt.with_suffix(".json.tmp")
    partial.write_text(json.dumps(record,indent=2)+"\n", encoding="utf8")
    partial.replace(receipt)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--article-xml-gz", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    tables, checksum = read_article(args.article_xml_gz)
    positions = coordinates(tables)
    args.out.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as executor:
        jobs = [executor.submit(verified_download, a, positions, args.out, checksum) for a in MD5]
        records = [job.result() for job in jobs]
    report = {"paper":"P107","article_xml_sha256":checksum,"build":"GRCh38",
              "positions":sum(map(len,positions.values())),"datasets":records}
    (args.out / "sources.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print(json.dumps([(r["accession"],r["source_rows"],r["selected_rows"]) for r in records]))


if __name__ == "__main__":
    main()
