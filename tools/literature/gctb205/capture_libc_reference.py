"""Record the existing native Linux C-locale atof -> float oracle; no install/model."""
import ctypes
import hashlib
import json
import locale
from pathlib import Path
import platform
import struct
import sys

TOKENS=['0','-0','0.066138','1.23456789','NA','-NA','1e-3junk','1e+','0x1.8p2','-0x1.8','0x','inf','-Infinity','NaN','-nan(payload)','1e400','-1e-400','+','.5x','123,456','0x1p','0x1.2p-3tail']


def capture(out):
    assert sys.platform=='linux'and not out.exists()
    locale.setlocale(locale.LC_NUMERIC,'C')
    libc=ctypes.CDLL(None);libc.atof.argtypes=[ctypes.c_char_p];libc.atof.restype=ctypes.c_double
    result=dict(source='Actual unmodified platform libc atof followed by float32 assignment',platform=platform.platform(),python=platform.python_version(),libc=platform.libc_ver(),locale='C',
        generator=dict(bytes=Path(__file__).stat().st_size,sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),
        cases=[dict(token=t,float32_bits_hex=struct.pack('>f',libc.atof(t.encode())).hex())for t in TOKENS],
        scope='Hexadecimal 32-bit words. C-locale prefix conversion only; no full GWAS reader or Bayesian model executed. NaN payload/sign not portable.')
    out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8');return result


if __name__=='__main__':
    capture(Path(sys.argv[1]))
