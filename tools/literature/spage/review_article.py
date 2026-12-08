"""Check the six reported SpaGE benchmarks against Table 1 and manuscript result paragraphs."""
import hashlib
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

# Table 1 and per-assay Results, Nature/NAR identities are kept separate.
EXPECTED={"STARmap_AllenVISp":(1549,1020,14249,34617,.125),"osmFISH_Zeisel":(3405,33,1691,15075,.203),
          "osmFISH_AllenSSp":(3405,33,5577,30527,.199),"osmFISH_AllenVISp":(3405,33,14249,34617,.203),
          "MERFISH_Moffit":(64373,155,31299,18646,.275),"seqFISH_AllenVISp":(524,10000,14249,34617,.154)}


def main(src,dest):
    x=ET.parse(src);table=x.find(".//table-wrap[@id='tbl1']")
    d={}
    for row in table.findall(".//tr")[2:]:
        cells=[" ".join("".join(n.itertext()).split()) for n in row];pair=cells[0].split(" (")[0]
        observed=[int(cells[j].replace(",","")) for j in (1,2,4,5)];assert tuple(observed)==EXPECTED[pair][:4]
        median=EXPECTED[pair][4]
        paragraphs=[" ".join("".join(n.itertext()).split()) for n in x.findall(".//body//p")]
        hits=[p for p in paragraphs if pair in p and "median Spearman correlation of "+str(median) in p]
        assert len(hits)==1,(pair,hits)
        d[pair]=dict(spatial_cells=observed[0],spatial_genes=observed[1],rna_cells=observed[2],rna_genes=observed[3],
                     median_spearman=median,results_paragraph_sha256=hashlib.sha256(hits[0].encode()).hexdigest())
    assert set(d)==set(EXPECTED)
    record=dict(status="PASS",method_paper_doi="10.1093/nar/gkaa740",pmcid="PMC7544237",
                source="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7544237/fullTextXML",
                xml_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),table="Table 1",benchmark_pairs=d,
                role="Original method paper benchmarks. P009 is the separate fixed-corpus study using SpaGE.")
    dest.write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":main(Path(sys.argv[1]),Path(sys.argv[2]))
