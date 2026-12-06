"""In-memory P071 public BAM-prefix, HTTP and resumable cache boundary tests."""
import io
import json
import struct
import unittest
from unittest.mock import Mock, patch
import urllib.error
import zlib

import p071_archive as scan


def bgzf(data):
    stream=zlib.compressobj(wbits=-15)
    body=stream.compress(data)+stream.flush()
    length=18+len(body)+8
    return (bytes.fromhex("1f8b08040000000000ff060042430200")+struct.pack("<H",length-1)
            +body+struct.pack("<II",zlib.crc32(data),len(data)))


def header(refs=()):
    text=b"@HD\tVN:1.6\n@RG\tID:public-control\n"
    out=b"BAM\x01"+struct.pack("<i",len(text))+text+struct.pack("<i",len(refs))
    for name,length in refs:
        out+=struct.pack("<i",len(name))+name+struct.pack("<i",length)
    return out


def record(ref=-1,flag=4):
    core=struct.pack("<iiBBHHHiiii",ref,2 if ref>=0 else -1,2,0,0,0,flag,0,-1,-1,0)
    return struct.pack("<i",34)+core+b"q\0"


def response(data,status,headers):
    result=io.BytesIO(data);result.status=status;result.headers=headers
    return result


class Boundaries(unittest.TestCase):
    def test_complete_multiblock_header_and_trailing_record(self):
        allbytes=header([(b"1\0",1000)])+record(0,0)+record()+record()[:-1]
        blocks=bgzf(allbytes[:17])+bgzf(allbytes[17:])
        for stream in (blocks,blocks[:-4],blocks+bgzf(b"")[:7]):
            result=scan.inspect_bam(stream)
            self.assertEqual((1,1,1,True),(result["reference_sequences"],result["mapped_records_in_prefix"],
                                          result["unmapped_records_in_prefix"],result["has_read_group"]))

    def test_no_dictionary(self):
        self.assertEqual(1,scan.inspect_bam(bgzf(header()+record()))["unmapped_records_in_prefix"])
        for ref,flag in ((0,0),(0,4),(-1,0)):
            with self.subTest(ref=ref,flag=flag),self.assertRaises(ValueError):
                scan.inspect_bam(bgzf(header()+record(ref,flag)))
        with self.assertRaises(ValueError):
            scan.inspect_bam(bgzf(header([(b"1\0",100)])+record(1,0)))

    def test_every_dictionary_truncation(self):
        raw=header([(b"1\0",100)])
        for trim in range(1,11):
            with self.subTest(trim=trim),self.assertRaises(ValueError):
                scan.inspect_bam(bgzf(raw[:-trim]))
        for name,length in ((b"1X",100),(b"a\0b\0",100),(b"1\0",-1)):
            with self.subTest(name=name,length=length),self.assertRaises(ValueError):
                scan.inspect_bam(bgzf(header([(name,length)])))

    def test_bounds_and_member_integrity(self):
        fmt=header()+record()
        crc=bytearray(bgzf(fmt));crc[-8]^=1
        with self.assertRaises(zlib.error):
            scan.inspect_bam(crc)
        with self.assertRaises(ValueError):
            scan.inspect_bam(b"X"*65537)
        with self.assertRaises(ValueError):
            scan.inspect_bam(bgzf(fmt).replace(b"BC",b"XX",1))
        bad=bytearray(record());bad[12]=255
        with self.assertRaises(ValueError):
            scan.inspect_bam(bgzf(header()+bad))

    def test_response_checks(self):
        options={"Content-Range":"bytes 0-2/9","Content-Length":"3"}
        data,metadata=scan.read_response(response(b"BAM",206,options),True)
        self.assertEqual((b"BAM",3), (data,metadata["compressed_prefix_bytes"]))
        data,metadata=scan.read_response(response(b"A"*70000,200,{"Content-Length":"70000"}),True)
        self.assertEqual((65536,200),(len(data),metadata["http_status"]))
        for headers in ({}, {"Content-Range":"bytes 1-3/8"}, {"Content-Range":"bytes 0-65536/100000"},
                        {"Content-Range":"bytes 0-3/3"}, {"Content-Range":"bytes 0-3/4"},
                        {"Content-Range":"bytes 0-2/9","Content-Length":"4"},
                        {"Content-Range":"bytes 0-2/9","Content-Encoding":"gzip"}):
            with self.subTest(headers=headers),self.assertRaises(scan.RangeError):
                scan.read_response(response(b"abc",206,headers),True)

    def test_resumable_sources_and_retry_counts(self):
        zero=scan.inspect_bam(bgzf(header()+record()))
        source={"run":"HRR1","manifest_md5":"a"*32}
        path=Mock();path.is_file.return_value=True
        def cache(data):
            path.read_text.return_value=json.dumps(data);return scan.read_cache(path,source)
        self.assertEqual("legacy_zero_dictionary",cache(zero)[0])
        self.assertIsNone(cache(dict(zero,reference_sequences=1)))
        self.assertIsNone(cache(dict(zero,mapped_records_in_prefix=1)))
        current=dict(zero,schema_version=scan.SCHEMA,source=source,parser_sha256=scan.PARSER_SHA,
                     retrieval={"http_status":206,"compressed_prefix_bytes":34,"compressed_prefix_sha256":"a"*64})
        self.assertEqual("current",cache(current)[0])
        self.assertIsNone(cache(dict(current,source={})))
        bad=urllib.error.URLError(TimeoutError("timeout"))
        good=response(b"abc",206,{"Content-Range":"bytes 0-2/3"})
        with patch.object(scan.urllib.request,"urlopen",side_effect=[bad,good]),patch.object(scan.time,"sleep"):
            errors=scan.Counter()
            self.assertEqual(b"abc",scan.fetch("https://example.invalid",True,2,errors)[0])
            self.assertEqual({"timeout":1},dict(errors))


if __name__=="__main__":
    unittest.main()
