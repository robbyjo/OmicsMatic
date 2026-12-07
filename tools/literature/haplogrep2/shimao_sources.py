"""Recover the two public mitochondrial deposits cited by the Shimao study (P071)."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlencode, urlsplit

GWH = "https://ngdc.cncb.ac.cn/gwh/gsa/ajax/getAssembliesListByBioProjectAccession/PRJCA009290"
QUERY = dict(term="PRJCA028402", page=1, length=300, sortField="date", sortRule="desc",
             seqLength1="", seqLength2="", updateDate1="", updateDate2="", speciesName="",
             moleculeTypeName="", dataTypeName="Nucleotide", dataSource="", searchType=1)
GENBASE = "https://ngdc.cncb.ac.cn/genbase/search/advanced/query?" + urlencode(QUERY)
DNA = frozenset("ACGTRYSWKMBDHVN-")


def fetch(url):
    result = subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location", "--retry", "4",
                             "--retry-all-errors", "--retry-delay", "1", "--connect-timeout", "12",
                             "--max-time", "45", "--user-agent", "OmicsMatic public human study audit", url],
                            check=True, capture_output=True)
    return result.stdout


def sources(gwh, genbase):
    assemblies = gwh["assembliesList"]
    entries = genbase["data"]
    if len(assemblies) != gwh["count"] or len(entries) != genbase["totalHits"]:
        raise ValueError("Incomplete CNCB project page")
    for item in assemblies:
        links = [x["link"] for x in item["downloadLinks"]["downloadLinksList"] if x["label"] == "DNA"]
        if len(links) != 1 or urlsplit(links[0]).hostname != "download.cncb.ac.cn":
            raise ValueError("Unexpected Genome Warehouse download for " + item["accession"])
        yield "GWH", item["accession"], None, None, links[0]
    for item in entries:
        if item["organism"] != "Homo sapiens" or "mitochondrion" not in item["definition"].lower():
            raise ValueError("Unexpected GenBase project record " + item["accession"])
        accession = item["accession"]
        url = "https://ngdc.cncb.ac.cn/genbase/api/file/fasta?" + urlencode({"acc": accession})
        yield "GenBase", accession, item["isolate"], int(item["length"]), url


def read_record(job):
    source, accession, alias, length, url = job
    data = fetch(url)
    fasta = gzip.decompress(data) if source == "GWH" else data
    header, *lines = fasta.decode("ascii").splitlines()
    sequence = "".join(line.strip().upper() for line in lines)
    if not header.startswith(">") or not sequence or (set(sequence) - DNA):
        raise ValueError("Unexpected FASTA record for " + accession)
    if source == "GWH":
        fields = dict(s.split("=",1) for s in header.split("\t") if "=" in s)
        alias, length = fields["OriSeqID"], int(fields["Len"])
        if not header[1:].startswith(accession[:-1]) or "Mitochondrion" not in header:
            raise ValueError("Assembly identity mismatch for " + accession)
    elif header.split()[0] != ">" + accession:
        raise ValueError("GenBase accession mismatch for " + accession)
    if length != len(sequence):
        raise ValueError("Sequence length mismatch for " + accession)
    record = dict(source=source, accession=accession, isolate=alias, fasta_header=header[1:],
                  length=len(sequence), url=url, bytes=len(data), sha256=hashlib.sha256(data).hexdigest(),
                  normalized_sequence_sha256=hashlib.sha256(sequence.encode("ascii")).hexdigest())
    return record, sequence


def recover(out):
    if out.exists():
        raise FileExistsError(out)
    gwh, genbase = (json.loads(fetch(url)) for url in (GWH, GENBASE))
    jobs = sorted(sources(gwh, genbase), key=lambda job: job[1])
    if len({job[1] for job in jobs}) != len(jobs):
        raise ValueError("Repeated record accession")
    with ThreadPoolExecutor(max_workers=5) as pool:
        data = list(pool.map(read_record, jobs))
    out.mkdir()
    (out / "assemblies.fasta").write_bytes("".join(">" + row["accession"] + "\n" + seq + "\n"
                                                    for row, seq in data).encode("ascii"))
    (out / "records.json").write_bytes((json.dumps([row for row, seq in data], indent=2) + "\n").encode())
    print("Recovered", len(data), "records from the two P071 deposits", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    recover(parser.parse_args().out)
