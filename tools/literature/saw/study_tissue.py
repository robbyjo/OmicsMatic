"""Compare all per-gene and whole-bin values from a public GEM to a native SAW expression export."""
import argparse
import gzip
import json
from pathlib import Path
import duckdb


def sql_path(p):
    return "'"+str(p).replace("'","''")+"'"


def run(a):
    con=duckdb.connect(str(a.database))
    con.execute("set threads=5")
    con.execute("set memory_limit='24GB'")
    con.execute("set preserve_insertion_order=false")
    cols=["geneID","x","y","MIDCount","ExonCount"];meta={};comments=0
    with gzip.open(a.gem,"rt") as f:
        for line in f:
            if line.startswith("#"):
                comments+=1
                key,sep,value=line[1:].strip().partition("=")
                if sep:meta[key]=value
            else:
                header=line.rstrip("\r\n").split("\t");break
    assert header in (cols,cols[:-1])
    # Given a GEM, SAW/GEFtools' transform may move the local coordinate origin.
    # Only an explicit recorded convention can select that origin.
    bx,by=a.origin_x,a.origin_y
    if not con.execute("select count(*) from information_schema.tables where table_name='expected'").fetchone()[0]:
        coltypes="{"+", ".join(sql_path(x)+": "+sql_path("VARCHAR" if x=="geneID" else "BIGINT") for x in header)+"}"
        source=f"read_csv({sql_path(a.gem)}, delim='\t', skip={comments+1}, header=false, auto_detect=false, quote='', escape='', columns={coltypes})"
        exon="sum(ExonCount)::BIGINT" if "ExonCount" in header else "NULL::BIGINT"
        con.execute(f"""create table expected as select geneID gene,
            (((x-{bx})//{a.bin_size})*{a.bin_size})::integer x,
            (((y-{by})//{a.bin_size})*{a.bin_size})::integer y,
            sum(MIDCount)::BIGINT umi,{exon} exon,count(*)::integer source_records
            from {source} group by geneID,2,3""")
        con.execute("create table whole as select x,y,sum(umi)::bigint umi,sum(exon)::bigint exon,count(*)::bigint genes from expected group by x,y")
        con.execute("create table origin as select ?::int x,?::int y,?::int bin_size",[bx,by,a.bin_size])
    assert con.execute("select * from origin").fetchone()==(bx,by,a.bin_size)
    totals=con.execute("""select count(*),count(distinct gene),sum(source_records)::bigint,
        sum(umi)::bigint,sum(exon)::bigint, max(umi) from expected""").fetchone()
    result=dict(gem=a.gem.name,metadata=meta,bin_size=a.bin_size,origin_x=bx,origin_y=by,
                occupied_gene_bins=totals[0],genes=totals[1],source_rows=totals[2],umi=totals[3],
                exon=totals[4],max_bin_gene_umi=totals[5],occupied_bins=con.execute("select count(*) from whole").fetchone()[0])
    if a.native:
        records=[]
        for output,expected,colnames,keys,numeric in [
            ("gene-expression.tsv","expected",{"geneID":"gene","x":"x","y":"y","MIDCount":"umi","ExonCount":"exon"},["gene","x","y"],["umi","exon"]),
            ("whole-expression.tsv","whole",{"x":"x","y":"y","geneCount":"genes","MIDCount":"umi","ExonCount":"exon"},["x","y"],["umi","exon","genes"])]:
            file=a.native/output
            select=", ".join(f"{before}::{('VARCHAR' if after=='gene' else 'BIGINT')} {after}" for before,after in colnames.items())
            inp=f"read_csv({sql_path(file)}, delim='\t', header=true, all_varchar=true)"
            con.execute("create or replace temp table produced as select "+select+" from "+inp)
            count,distinct=con.execute(f"select count(*),count(distinct ({','.join(keys)})) from produced").fetchone()
            values=con.execute(f"""select count(*) filter(where a.{keys[0]} is null),
              count(*) filter(where b.{keys[0]} is null),
              {", ".join("count(*) filter(where a."+col+" is distinct from b."+col+" and a."+keys[0]+" is not null and b."+keys[0]+" is not null)" for col in numeric)}
              from {expected} a full join produced b using ({','.join(keys)})""").fetchone()
            records.append(dict(file=output,native_rows=count,unique_keys=distinct,native_only=values[0],source_only=values[1],
                                different_values=dict(zip(numeric,values[2:])),passed=count==distinct and not any(values)))
        result["native"]=records
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("gem","database","out"):ap.add_argument("--"+n,type=Path,required=True)
    ap.add_argument("--native",type=Path);ap.add_argument("--bin-size",type=int,required=True)
    ap.add_argument("--origin-x",type=int,default=0);ap.add_argument("--origin-y",type=int,default=0)
    a=ap.parse_args();assert a.bin_size>0;run(a)
