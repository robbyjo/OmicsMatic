"""Fetch and verify the original MIT Apex2R helper and its license into a new directory."""
import argparse
import hashlib
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

COMMIT='c8ff6b38b202919c34df41bc94809e96fee857ff'
BASE='https://raw.githubusercontent.com/lin-lab/apex/'+COMMIT+'/src/R/'
PINS={'Apex2R.r':'2cba19b4cafe8562a8425544864b621a97e1ee0add48fadb7cc383e3bcfdd2f3',
      'cond_p.R':'44fb8c7390d2f053d4ec33b2f90932b4f38ff5ecd064482eb7002048f84d2307',
      'xzReader.cpp':'7eb60336e48fb19ae031492eba77e852fa2ea1e92e0aca690ec385cce1a04e4f',
      'LICENSE':'4c2f4c7261d7e2417cc4c839030acaa44dad1d00b6bf1790465d16e4c82360f2'}


def install(destination):
    destination=destination.resolve()
    if destination.exists():raise FileExistsError(destination)
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        root=Path(tmp)
        for name,pin in PINS.items():
            with urlopen(BASE+name,timeout=90) as response:payload=response.read()
            if hashlib.sha256(payload).hexdigest()!=pin:raise ValueError('Unexpected SHA-256 '+name)
            (root/name).write_bytes(payload)
        destination.mkdir()
        try:
            for name in PINS:(root/name).rename(destination/name)
        except OSError:
            shutil.rmtree(destination)
            raise
    print('Verified original Apex2R source at',destination)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('new_directory',type=Path)
    install(p.parse_args().new_directory)
