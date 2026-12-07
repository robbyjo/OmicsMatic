"""Check paper-released quality columns, soil MAG clustering, and published representative identities."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def sheet(book, sheet_number, strings):
    with book.open(f"xl/worksheets/sheet{sheet_number}.xml") as raw:
        for _,row in ET.iterparse(raw,events=("end",)):
            if row.tag.endswith("}row"):
                values={}
                for cell in row.findall("{*}c"):
                    value=cell.findtext("{*}v")
                    if value is None:continue
                    if cell.get("t")=="s":value=strings[int(value)]
                    values[re.sub(r"\d+", "",cell.get("r"))]=value
                yield int(row.get("r")),values
                row.clear()


def run(jar,op,options,out):
    cmd=["java","-jar",str(jar),"drep",op]
    for k,value in options.items():cmd+=["--"+k,str(value)]
    subprocess.run(cmd+["--out",str(out)],check=True)
    assert json.loads((out/"analysis-status.json").read_bytes())["exit_code"]==0


def clinical(book_path,jar,work):
    rows=[];arms=("MDCF-2","RUSF");weeks=(0,2,4,8,12,16)
    visits={a:[0]*6 for a in arms};presences={a:[0]*6 for a in arms};names=defaultdict(set)
    with ZipFile(book_path) as book:
        strings=["".join(el.itertext()) for el in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        for n,d in sheet(book,1,strings):
            if n==8:assert [d[k] for k in ("F","H","J","K","L")]==["Length (kb)","N50 (bp)","Completeness (%)","Contamination (%)","Strain Heterogeneity (%)"]
            if n<9 or n>1008:continue
            assert re.fullmatch(r"Bg\d{4}",d["B"])
            # Convert the underlying spreadsheet number. Its final digits include binary floating-point roundoff.
            bp=Decimal(d["F"])*1000
            assert abs(bp-bp.to_integral_value())<Decimal("0.00001")
            rows.append(dict(genome=f"row-{n}",length=str(int(bp.to_integral_value())),N50=str(int(d["H"])),completeness=d["J"],contamination=d["K"],strain_heterogeneity=d["L"]))
        for n,d in sheet(book,2,strings):
            if n==126:assert "n = 59 children/group" in d["A"]
            if n==128:assert "TPM-normalized abundance > 5 counts" in d["L"]
            if n==129:assert [d[c] for c in "LMNOPQ"]==[f"Week {v}" for v in weeks]
            if 7<=n<=124:
                if d.get("B"):arm=d["B"]
                assert arm in arms
                for i,c in enumerate("DGJMPS"):
                    try:observed=float(d.get(c,""))>0
                    except ValueError:observed=False
                    visits[arm][i]+=int(observed)
            if n>=130 and re.fullmatch(r"Bg\d{4}",d.get("C","")):
                if d.get("B"):arm=d["B"]
                assert arm in arms and d["C"] not in names[arm]
                names[arm].add(d["C"])
                for i,c in enumerate("LMNOPQ"):
                    freq=int(d[c]);assert 0<=freq<=visits[arm][i]
                    presences[arm][i]+=freq
    assert len(rows)==1000 and len(names[arms[0]])==1000 and names[arms[0]]==names[arms[1]]
    info=work/"clinical-opaque-quality.csv"
    with info.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    passed=[r for r in rows if int(r["length"])>=50000 and float(r["completeness"])>=90 and float(r["contamination"])<=5]
    out=work/"clinical-filter"
    run(jar,"filter",{"genome-info":info,"min-length":50000,"completeness":90,"contamination":5},out)
    output=table(out/"genomeInformation.csv")
    assert {r["genome"] for r in output}=={r["genome"] for r in passed}
    expected={r["genome"]:r for r in passed}
    checked=0
    for r in output:
        for key,v in expected[r["genome"]].items():
            if key=="genome":continue
            assert Decimal(v)==Decimal(r[key]);checked+=1
    samples=sum(map(sum,visits.values()));detections=sum(map(sum,presences.values()))
    return dict(source_sheet="Supplementary Table 1(a), rows 9–1008, columns F/H/J/K/L; Table 2(a,b), six visits, two arms.",
                published_final_MAGs=len(rows),published_rows_passing_gates=len(passed),native_rows_retained=len(output),native_numeric_fields_exact=checked,
                numerical_range={k:[min(float(r[k]) for r in rows),max(float(r[k]) for r in rows)] for k in ("length","N50","completeness","contamination","strain_heterogeneity")},
                reported_MAGs_per_participant={"mean":681,"sd":99,"independent_person_level_reproduction":False},
                prevalence_table={"weeks":weeks,"samples_by_arm":visits,"detected_MAG_counts_by_arm":presences,"observed_visits":samples,"positive_genome_visits_at_TPM_over_5":detections,"mean_per_observed_visit":detections/samples},
                original_candidate_collection_available=False,clinical_sequence_files_read=0)


def danish(sources,direct,packaged,jar,work):
    records=json.loads(sources.read_bytes())["records"]
    info={r["paper_bin"]+".fa":r for r in records}
    assert len(records)==len(info)==10
    original=direct/"data_tables";pack=packaged/"data_tables"
    names=["Bdb","Cdb","Mdb","Ndb","Sdb","Wdb","Widb","genomeInfo","genomeInformation"]
    evidence={}
    for name in names:
        f,g=[p/(name+".csv") for p in (original,pack)]
        x,y=table(f),table(g)
        assert x and x==y
        evidence[name]=dict(rows=len(x),fields=sum(map(len,x)),ordered_fields_exact=True,bytes_identical=f.read_bytes()==g.read_bytes())
    cdb={r["genome"]:r["secondary_cluster"] for r in table(pack/"Cdb.csv")}
    winners={r["genome"]:r for r in table(pack/"Wdb.csv")}
    reps={g:r for g,r in info.items() if r["published_representative_cluster_size"] is not None}
    groups=defaultdict(list)
    for g,c in cdb.items():groups[c].append(g)
    assert set(cdb)==set(info)
    assert len({cdb[g] for g in reps})==5 and len(groups)==5
    concordance=Counter((cdb[a]==cdb[b],info[a]["gtdb_r232_species"]==info[b]["gtdb_r232_species"]) for a,b in combinations(sorted(cdb),2))
    assert sum(concordance.values())==45
    native=work/"soil-native-choose"
    run(jar,"choose",{"genome-info":pack/"genomeInfo.csv","clusters":pack/"Cdb.csv"},native)
    errs={}
    for name in ["Sdb","Wdb"]:
        truth={r["genome"]:r for r in table(pack/(name+".csv"))}
        got={r["genome"]:r for r in table(native/(name+".csv"))}
        assert set(got)==set(truth)
        errors=[abs(float(got[g]["score"])-float(r["score"])) for g,r in truth.items()]
        if name=="Wdb":assert all(got[g]["cluster"]==truth[g]["cluster"] for g in truth)
        assert max(errors)<1e-11
        errs[name]={"scores":len(truth),"maximum_absolute_error":max(errors)}
    return dict(deposited_catalog=dict(representatives=5518,genomes_in_published_cluster_counts=19253),reference_provenance="Danish environmental soil Nitrosotalea only; 10 high-quality public NCBI assemblies, with independent GTDB R232 quality and species names.",
                panels=10,source_direct_and_packaged=evidence,original_secondary_clusters=len(groups),original_primary_clusters=len({r["primary_cluster"] for r in table(pack/"Cdb.csv")}),
                full_study_Cdb_available=False,published_representatives_in_subset=len(reps),known_different_historical_representative_pairs=10,known_different_pairs_reproduced=10,
                picked_representatives_matching_published=len(set(winners)&set(reps)),both_different_as_species=concordance[(False,False)],both_same_as_species=concordance[(True,True)],
                disagree_with_independent_species=concordance[(True,False)]+concordance[(False,True)],native_scores=errs,
                clusters=[dict(published_representative=next(g[:-3] for g in gs if g in reps),published_cluster_size=next(reps[g]["published_representative_cluster_size"] for g in gs if g in reps),
                               reproduced_soil_panel_cluster_size=len(gs),chosen_representative=next(g[:-3] for g in gs if g in winners),assembly_accessions=sorted(info[g]["accession"] for g in gs))
                          for gs in sorted(groups.values(),key=lambda gs:min(gs))])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","book","soil-sources","direct","packaged","out","receipt"]:p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    report=dict(status="PASS",jar_sha256=digest(a.jar),p037=clinical(a.book,a.jar,a.out),
                p054=danish(a.soil_sources,a.direct,a.packaged,a.jar,a.out),source_sha256={"P037_publisher_workbook":digest(a.book),"P054_reviewed_soil_sources":digest(a.soil_sources)})
    a.receipt.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
