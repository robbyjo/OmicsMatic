#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Download the pinned public R049 audit inputs into a new directory."""
import argparse
import hashlib
from pathlib import Path
import urllib.request
import time
from http.client import HTTPException


PINS = {
    "THREE-CHANNELS.D/FID1A.ch": {
        "url": "https://raw.githubusercontent.com/ifpen/GC2ASM/b336d6af3f0952e796cc388e2edf054e8561679b/src/test/resources/THREE-CHANNELS.D/FID1A.ch",
        "bytes": 438136,
        "sha256": "0f1ce99160bc269d5ed35501b725b978fc01fb4a9473a1a48f4e250282ba6442"
    },
    "THREE-CHANNELS.D/Result.xml": {
        "url": "https://raw.githubusercontent.com/ifpen/GC2ASM/b336d6af3f0952e796cc388e2edf054e8561679b/src/test/resources/THREE-CHANNELS.D/Result.xml",
        "bytes": 252064,
        "sha256": "7168fc7c0e3d2b82bbd14fcc1c2a6547a7a0800ed0cdb16b2b8445277d4c3690"
    },
    "V179.D/FID1A.ch": {
        "url": "https://raw.githubusercontent.com/ifpen/GC2ASM/b336d6af3f0952e796cc388e2edf054e8561679b/src/test/resources/V179.D/FID1A.ch",
        "bytes": 580864,
        "sha256": "4f2e1062a252111e7e685b249d39009d5d3e92989049249e3e9aad003b6631de"
    },
    "V179.D/Result.xml": {
        "url": "https://raw.githubusercontent.com/ifpen/GC2ASM/b336d6af3f0952e796cc388e2edf054e8561679b/src/test/resources/V179.D/Result.xml",
        "bytes": 69318,
        "sha256": "c0e45976163c45bbd08ca38cca79d374abffe9c22f080645d3638c7e371c76b4"
    },
    "V181.D/FID1A.ch": {
        "url": "https://raw.githubusercontent.com/ifpen/GC2ASM/b336d6af3f0952e796cc388e2edf054e8561679b/src/test/resources/V181.D/FID1A.ch",
        "bytes": 53450,
        "sha256": "b9d1c10eb95b2e2131a4918b08b8aa5337989b45be65c4e5690d0fdf00045f10"
    },
    "V181.D/Result.xml": {
        "url": "https://raw.githubusercontent.com/ifpen/GC2ASM/b336d6af3f0952e796cc388e2edf054e8561679b/src/test/resources/V181.D/Result.xml",
        "bytes": 98084,
        "sha256": "4c876bb5712b2d943b5ad32ce5854698018e0b82f2dfc10cc0971ffab9a7056f"
    },
    "001F0101.D/FID1A.ch": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0101.D/FID1A.ch",
        "bytes": 34946,
        "sha256": "b9cb58d806954e5c21972e4d6d0368d44066d3fa3a84c6510f393400627a45a5"
    },
    "001F0101.D/Report.TXT": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0101.D/Report.TXT",
        "bytes": 4816,
        "sha256": "39a5c7dafbff2b453bb9549f410a30650947fb552eea6ea995971815ec0483e6"
    },
    "001F0102.D/FID1A.ch": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0102.D/FID1A.ch",
        "bytes": 34946,
        "sha256": "24d2a059d06276f812fdfd5c189e607fb1fc022e940644e55627b3029478cca3"
    },
    "001F0102.D/Report.TXT": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0102.D/Report.TXT",
        "bytes": 4702,
        "sha256": "9b7e783992744f3e160023ff8ccd56b0ed008e97d2eea6fbadcbc966b90bde43"
    },
    "001F0103.D/FID1A.ch": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0103.D/FID1A.ch",
        "bytes": 34946,
        "sha256": "8669903a8efe55283193c688b85cb821fbc1309d57693a82891f5a9073aa77e9"
    },
    "001F0103.D/Report.TXT": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0103.D/Report.TXT",
        "bytes": 4702,
        "sha256": "aaccd74bbddeb820ec7de2efaa17ea60bc0b12909fb9ea500029d00bdfff2d0c"
    },
    "001F0104.D/FID1A.ch": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0104.D/FID1A.ch",
        "bytes": 34946,
        "sha256": "d7767ae8cca91da1dc156e97dbdc400195f86f60baaf64f6e46773ca65d7a2cd"
    },
    "001F0104.D/Report.TXT": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt/001F0104.D/Report.TXT",
        "bytes": 4702,
        "sha256": "136d32aa0204440bee7563bce7b0096e67cb3069a7baf30c3bb04ac0f8a3cb83"
    },
    "PMC13478473.1.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13478473.1/PMC13478473.1.xml",
        "bytes": 178349,
        "sha256": "0f9b70730b8f9d28068a67f684bfeccc32fed3a0a1b9fc89bdd6dc8060706a09"
    },
    "GC2ASM-LICENCE.txt": {
        "url": "https://raw.githubusercontent.com/ifpen/GC2ASM/b336d6af3f0952e796cc388e2edf054e8561679b/LICENCE.txt",
        "bytes": 22961,
        "sha256": "0dd30a89613fc09bac233c5e45fcaf9d6c4eafaefa4a67852efbfe8a24e5d1d7"
    },
    "Chromhandler-LICENSE": {
        "url": "https://raw.githubusercontent.com/FAIRChemistry/Chromhandler/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/LICENSE",
        "bytes": 1071,
        "sha256": "29054cb70046fbed202319fd2362c4d1c6629737ec968205169616345f218d54"
    },
    "PMC13087407.1.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/PMC13087407.1.xml",
        "sha256": "e58ec91d08302b3621f42d9746c16c98d5899787d970ceefe024c0696bebe860",
        "bytes": 195358
    }
}


def download(directory):
    # Validate every response before opening any output files.
    data = {}
    for name, item in PINS.items():
        size, digest = item["bytes"], item["sha256"]
        request = urllib.request.Request(item["url"], headers={"User-Agent": "OmicsMatic-literature-verification"})
        for attempt in range(3):
            try:
                with urllib.request.urlopen(request, timeout=90) as response:
                    raw = response.read(size + 1)
                break
            except (OSError, HTTPException) as exc:
                if attempt == 2:
                    raise OSError(f"Cannot download {name}. {exc}") from exc
                time.sleep(2 ** attempt)
        if len(raw) != size or hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"Unexpected content for {name}. Retrieve the exact version listed in fetch.py.")
        data[name] = raw
    directory.mkdir(parents=True)
    for name, content in data.items():
        (directory / name).parent.mkdir(parents=True, exist_ok=True)
        with (directory / name).open("xb") as stream:
            stream.write(content)
    print(f"Verified {len(data)} originals in {directory}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True, metavar="NEW")
    dest = cli.parse_args().out
    if dest.exists():
        cli.exit(2, "FAIL2. Use a new directory or use existing references.\n")
    try:
        download(dest)
    except (OSError, TimeoutError) as exc:
        cli.exit(3, f"SKIP3. {exc}. Check network and write access or use local references.\n")
    except ValueError as exc:
        cli.exit(2, f"FAIL2. {exc}\n")
