import hashlib
import json
import posixpath
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as E
def table(path,sheet):
    ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    rel='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'
    with ZipFile(path) as z:
        book=E.fromstring(z.read('xl/workbook.xml')); rels=E.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        selected=next(sh for sh in book.iter(ns+'sheet') if sh.get('name')==sheet)
        target=next(r.get('Target') for r in rels if r.get('Id')==selected.get(rel))
        loc=target.lstrip('/') if target.startswith('/') else posixpath.normpath('xl/'+target)
        ss=[''.join(i.itertext()) for i in E.fromstring(z.read('xl/sharedStrings.xml')).iter(ns+'si')] if 'xl/sharedStrings.xml' in z.namelist() else []
        rows=[]
        for row in E.fromstring(z.read(loc)).iter(ns+'row'):
            cells={}
            for c in row.iter(ns+'c'):
                v=c.findtext(ns+'v') or ''; v=ss[int(v)] if c.get('t')=='s' and v else v
                if v:cells[c.get('r')]=v
            if cells:rows.append(cells)
        return rows

def workbook_results(sources):
    for basename, digest in [("R033.xlsx", "dffba13427f9cec18291211e1667d13150425839451e1a64abe0a240889a26b9"),
                             ("R039.xlsx", "91b5b4890a2727ae4de1aa158a61dae48e21b3f70da88c4fa9b86f417b8744c3")]:
        if hashlib.sha256((sources/basename).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected public result workbook digest: {basename}")
    result = {}
    for sheet, expected, threshold in [("ST13",222,.00023),("ST14",106,.00047)]:
        rows = table(sources/"R033.xlsx",sheet)
        header = rows[1]
        data = rows[3:]
        assert len(data) == expected
        result[sheet] = dict(cell_types=expected, tests=8*expected, published_threshold=threshold, clusters={})
        for a,b in zip("DFHJLNPR","EGIKMOQS"):
            obs = []
            missing_p = 0
            missing_beta = 0
            for row in data:
                idx = next(iter(row))[1:]
                observed_p = row.get(b+idx, "NA")
                observed_beta = row.get(a+idx, "NA")
                missing_p += int(observed_p == "NA")
                missing_beta += int(observed_beta == "NA")
                if observed_p != "NA" and observed_beta != "NA":
                    obs.append((float(observed_p),float(observed_beta),row["C"+idx],idx))
            assert all(0<=p<=1 for p,_,_,_ in obs)
            p,beta,cell,idx = min(obs)
            result[sheet]["clusters"][header[a+"3"]] = dict(reported_pairs=len(obs),unreported_p_values=missing_p,unreported_coefficients=missing_beta,below_published_cutoff=sum(v[0]<threshold for v in obs),
                    below_exact_bonferroni=sum(v[0]<.05/expected for v in obs), strongest_cell_type=cell,
                    log_enrichment=beta, p=p, coefficient_cell=a+idx, p_cell=b+idx)
    rows = table(sources/"R039.xlsx","ST17")
    entries = []
    for row in rows[4:]:
        idx = next(iter(row))[1:]
        for label,cols in [("iPSYCH-before11","BCDE"),("iPSYCH-after10","FGHI")]:
            beta,se,p,adj = [float(row[c+idx]) for c in cols]
            entries.append(dict(age_at_diagnosis=row["A"+idx],score=label,n_autistic_non_autistic=row["J"+idx],
                         coefficient_cell=cols[0]+idx,beta=beta,se=se,p=p,p_by_published=adj))
    # Step up across all six published P values for Benjamini-Yekutieli.
    n=len(entries)
    assert n==6
    factor=n*sum(1/i for i in range(1,n+1))
    last=1.
    for rank,j in reversed(list(enumerate(sorted(range(n),key=lambda j:entries[j]["p"]),1))):
        last=min(last,entries[j]["p"]*factor/rank)
        entries[j]["p_by_recomputed"]=last
    return dict(R033=result,R039=dict(sheet="ST17",joint_model_count=3,coefficients=entries,
                     maximum_by_difference=max(abs(x["p_by_recomputed"]-x["p_by_published"]) for x in entries)))
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description="Audit the released R033 and R039 supplementary tables.")
    p.add_argument("--sources",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    results = workbook_results(a.sources)
    with a.out.open("x",encoding="utf8") as dest:
        json.dump(results,dest,indent=2)
        dest.write("\n")
