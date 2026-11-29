"""Original six admission controls plus three compressed-metadata portability controls."""
import base64,copy,gzip,unittest
import bwa_mem2_catalog as old
import bwa_mem2_current_catalog as current
import test_bwa_mem2_catalog as historical

class PortableCatalogTest(historical.CatalogTest):
 @classmethod
 def setUpClass(cls):
  cls.encoding=current.metadata_encoding_context();cls.encoding.__enter__()
  try:super().setUpClass()
  except BaseException:cls.encoding.__exit__(None,None,None);raise
 @classmethod
 def tearDownClass(cls):cls.encoding.__exit__(None,None,None)

class MetadataEncodingTest(unittest.TestCase):
 def test_gzip_header_and_compression_may_differ_only_for_identical_original_bytes(self):
  root=old.ROOT;original=old.compatibility(root);different=copy.deepcopy(original)
  for row in different['paths'][0]['edits']:
   raw=gzip.decompress(base64.b64decode(row['before_gzip_base64']));compressed=bytearray(gzip.compress(raw,compresslevel=1,mtime=0));compressed[9]=0 if compressed[9]!=0 else 255;row['before_gzip_base64']=base64.b64encode(compressed).decode()
  self.assertEqual(current.portable_descriptor(root,original,different),different)
 def test_changed_uncompressed_before_bytes_still_fail(self):
  root=old.ROOT;original=old.compatibility(root);different=copy.deepcopy(original);different['paths'][0]['edits'][0]['before_gzip_base64']=base64.b64encode(gzip.compress(b'changed scientific source',mtime=0)).decode()
  with self.assertRaises(Exception):current.portable_descriptor(root,original,different)
 def test_changed_source_coordinates_hashes_or_scientific_scope_still_fail(self):
  root=old.ROOT;original=old.compatibility(root)
  for change in('coordinate','digest','scope'):
   different=copy.deepcopy(original)
   if change=='coordinate':different['paths'][0]['edits'][0]['after_start_line']+=1
   elif change=='digest':different['paths'][0]['after_sha256']='0'*64
   else:different['scope']='Permit scientific source changes'
   with self.subTest(change=change),self.assertRaises(Exception):current.portable_descriptor(root,original,different)

if __name__=='__main__':unittest.main()
