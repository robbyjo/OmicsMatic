"""Capture the publicly readable P104 result-folder inventory without downloading controlled data."""
import argparse
import json
from pathlib import Path
import requests

BASE = "https://repo-prod.prod.sagebase.org/repo/v1"


def main(a):
    pending = ["syn61929919"]
    rows = []
    while pending:
        parent = pending.pop()
        body = {"parentId":parent, "includeTypes":["file","folder","link","table"]}
        while True:
            r = requests.post(BASE+"/entity/children",json=body,timeout=45)
            r.raise_for_status()
            payload = r.json()
            for item in payload["page"]:
                record = {k:item[k] for k in ["id","name","type","versionNumber"] if k in item}
                record["parent"] = parent
                rows.append(record)
                if item["type"].endswith("Folder"):
                    pending.append(record["id"])
            if not payload.get("nextPageToken"):
                break
            body["nextPageToken"] = payload["nextPageToken"]
    a.out.write_text(json.dumps(rows,indent=2))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
