"""Audit all frozen primary articles and extract P147's reported GWAS locus counts."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs,words


def audit(cache):
    catalog=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    rx=re.compile(r"(?<![a-zA-Z0-9])LTPI(?![a-zA-Z0-9])",re.I)
    hits={};table=[];corpus={}
    for p in catalog:
        key=p["paper_id"]
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes());h=hashlib.sha256(raw).hexdigest()
        assert h==p["xml_sha256"];corpus[key]=h
        tree=ET.fromstring(raw)
        if not rx.search(" ".join(tree.itertext())):continue
        rows=[]
        for source in paragraphs(tree):
            if rx.search(source["text"]):
                rows.append(dict(section=source["section"],paragraph=source["paragraph_index"],
                                 sha256=hashlib.sha256(source["text"].encode()).hexdigest()))
        assert key=="P147" and rows
        primary=next(r for r in rows if r["paragraph"]==99)
        assert primary["sha256"]=="6ce01a6649fbd01683e64a254710bd6df06f673ba0f415d4a6ddbe1f004f8b1e"
        notes=next(n for n in tree.iter("notes") if n.findtext("title")=="Code availability")
        code_text=words(notes.find("p"))
        source_hash=hashlib.sha256(code_text.encode()).hexdigest()
        assert source_hash=="f98464006e559d724dbfff6dc5a0d7394891f1caa4f699203af8ec49b9920b45"
        assert "Python package implementing LTPI (v1.0)" in code_text and "10.5281/zenodo.14531633" in code_text
        code=dict(section="Code availability",paragraph_in_section=1,sha256=source_hash,version="1.0",
                  archive_doi="10.5281/zenodo.14531633",version_excerpt=code_text.split(". ATSA")[0]+".",
                  repository="https://github.com/cuelee/LTPI/")
        hits[key]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=h,primary=primary,
                       code_availability=code,mentions=rows)
        tab=next(t for t in tree.findall(".//table-wrap") if t.findtext("label")=="Table 2")
        for tr in tab.findall(".//tr")[1:]:
            values=["".join(e.itertext()) for e in tr if e.tag=="td"]
            disease,n,bin_traits,con_traits,ltpi,ng,gwas,nl,ltfh=values
            table.append(dict(disease=disease,n_LTPI=int(n.replace(",","")),binary=int(bin_traits),quantitative=int(con_traits),
                        reported_LTPI_loci=ltpi,reported_PheCode_loci=gwas,reported_LTFH_loci=ltfh))
    assert len(catalog)==250 and list(hits)==["P147"] and len(table)==9
    return dict(status="PASS",frozen_papers=len(catalog),direct_uses=len(hits),papers=hits,
                ordered_corpus_sha256=hashlib.sha256(json.dumps(corpus,sort_keys=True).encode()).hexdigest(),
                reported_version="LTPI 1.0",published_table_2=table,
                use="Estimate genetic liability conditional on related binary or quantitative phenotype information. Evaluate prediction in eMERGE and use liability as an outcome for REGENIE 3.2.2 GWAS of nine UK Biobank diseases.",
                historical_reference="The authors used UKB LD, FUMA 1.0.0 and merged loci. Numbers of significant SNPs in public files are a separate unit.")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--xml-cache",required=True,type=Path);cli.add_argument("--out",required=True,type=Path)
    a=cli.parse_args();result=audit(a.xml_cache)
    with a.out.open("x",encoding="utf8",newline="\n") as f:json.dump(result,f,indent=2);f.write("\n")
