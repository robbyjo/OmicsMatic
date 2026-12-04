import csv,hashlib,io,json,zipfile
from pathlib import Path
import openpyxl

def paper_tables():
    with zipfile.ZipFile("brain-tables.zip") as archive:
        wb=openpyxl.load_workbook(io.BytesIO(archive.read("2024-09-19723C-s3/TableS1-14.xlsx")),read_only=True,data_only=True)
    counts={}
    for suffix in ("4","5","6"):
        rows=iter(wb["TableS"+suffix].values)
        head=next(rows)
        assert head[:2]==("snTIM","N(Genes)")
        for r in rows:
            if r[0] is None:continue
            counts[r[0]]=int(r[1])
    with open("published-models.tsv","w",newline="") as out:
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow(["ancestry","model","gene","snps","r2","p","q"])
        for suffix in ("7","8","9"):
            rows=iter(wb["TableS"+suffix].values)
            h=next(rows)
            assert h[:11]==("snTIM","Gene","Gene name","Chromosome","Window start","Window end","N(SNPs in window)","N(SNPs in model)","CV R2","CV p-value","CV FDR")
            for r in rows:
                if r[0] is None:continue
                ancestry,model=r[0].split(" ",1)
                writer.writerow([ancestry,model,r[1],r[7],r[8],r[9],r[10]])
    with zipfile.ZipFile("brain-figures.zip") as z:
        figures={Path(n).name:z.read(n).decode("utf-8-sig").strip() for n in z.namelist() if n.endswith(("/Fig1A.csv","/Fig1B.csv"))}
    valve=openpyxl.load_workbook("valve-tables.xlsx",read_only=True,data_only=True)["ST9"]
    rows=iter(valve.values);next(rows);next(rows);h=next(rows)
    assert h[:10]==("gene","gene_name","Chr","Pos_Start","Pos_End","effect_est","zscore","pvalue","P_FDR","P_Bonf")
    valve_rows=[r for r in rows if isinstance(r[0],str) and r[0].startswith("ENSG")]
    assert len({r[0] for r in valve_rows})==len(valve_rows)
    observed={"reported_TWAS_rows":len(valve_rows),"bonferroni_lt_0.05":sum(r[9]<.05 for r in valve_rows),
              "FDR_lt_0.05":sum(r[8]<.05 for r in valve_rows),"first_gene":valve_rows[0][1],
              "also_colocalized_PPH4_gt_0.75":sum(isinstance(r[11],(float,int)) and r[11]>.75 and r[7]<.05/10574 for r in valve_rows),
              "estimated_total_tests_from_first_bonferroni":round(valve_rows[0][9]/valve_rows[0][7])}
    Path("paper-controls.json").write_text(json.dumps({"published_counts":counts,"figure_data":figures,"aortic_valve_ST9":observed},indent=2)+"\n")
    print("Published model families",len(counts),"valve",observed,flush=True)

if __name__=="__main__":
    paper_tables()
