"""Preserve only the exact public source records used to derive the 14 ancient target columns."""
import argparse,hashlib,json
from pathlib import Path
from study_aadr import readrange
def retain(root):
    meta=json.loads((root/"targets/P025-AADR/participants.json").read_bytes())
    info=json.loads((root/"publication/STUDY-AADR.json").read_bytes())
    folder=root/"public-source-ranges";folder.mkdir(mode=0o700)
    for who,r in meta.items():
        data,_=readrange(r["start"],r["end"],info["source_etag"])
        assert hashlib.sha256(data).hexdigest()==r["sha256"]
        with (folder/(who+".tgeno-record")).open("xb") as f:f.write(data)
    assert len(list(folder.iterdir()))==14
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);retain(p.parse_args().root)
