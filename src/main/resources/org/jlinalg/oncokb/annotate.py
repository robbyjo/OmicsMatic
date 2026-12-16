"""Private local bridge to the separately installed OncoKB Annotator."""
import argparse, contextlib, csv, gzip, hashlib, importlib.util, itertools, json, logging, os, re, sys, tempfile
from pathlib import Path
from urllib.parse import urlsplit

FILES = {"mutation": ("MafAnnotator.py","ee13817eee73347a3b5c71f1c6e4238331a598b45053350421007f8c325d4d62"),
         "cna": ("CnaAnnotator.py","7b7f5288b9899a89a1835b81a54e8dc6120f79b47af9e331490ec268573be781"),
         "structural": ("StructuralVariantAnnotator.py","37c73ec2e19c01938ecaa83e2ac6d344125483cf3e5bea8d23488b8befc84518"),
         "fusion": ("FusionAnnotator.py","b9e51ac3aeadce19eaa102dd0c8ebd0810c4342f1b0e458694c9613e1c86b903")}
CORE = "cdeb01c315286a3251e04e185ae8eaf56adf74b40fb5b47dd6acfb8c7bc2983b"
HOSTS={"demo":"demo.oncokb.org","licensed":"www.oncokb.org"}
ENDPOINT={"mutation":"mutations/byProteinChange","cna":"copyNumberAlterations","structural":"structuralVariants","fusion":"structuralVariants"}
GENE=re.compile(r"[A-Za-z][A-Za-z0-9.-]{0,49}")
TUMOR=re.compile(r"[A-Z0-9][A-Z0-9_-]{0,31}")
CLASS=set(("Missense_Mutation Nonsense_Mutation Nonstop_Mutation Silent Frame_Shift_Del Frame_Shift_Ins In_Frame_Del In_Frame_Ins Splice_Site Splice_Region Translation_Start_Site Targeted_Region Intron RNA IGR 3'UTR 5'UTR 3'Flank 5'Flank").split())

# Ensembl gene extents on the two assemblies. Only for restricting live public-demo genomic queries.
DEMO_LOCI = {"GRCH37":{"7":(140419127,140624564),"17":(7565097,7590856),"6":(117609463,117747018)},
             "GRCH38":{"7":(140719327,140925199),"17":(7661779,7687546),"6":(117287353,117425946)}}
DEMO_REFSEQ = {"GRCH37":{"NC_000007.13":"7","NC_000017.10":"17","NC_000006.11":"6"},
               "GRCH38":{"NC_000007.14":"7","NC_000017.11":"17","NC_000006.12":"6"}}
GENOMIC_FIELDS = ("CHROMOSOME","START_POSITION","END_POSITION","REFERENCE_ALLELE","TUMOR_SEQ_ALLELE1","TUMOR_SEQ_ALLELE2")
HGVS_GENOME = re.compile(r"(?P<chr>(?:chr)?(?:[0-9]{1,2}|X|Y|M|MT)|(?:NC|NG|NT|NW)_[0-9]+(?:\.[0-9]+)?):g\.(?P<start>[1-9]\d*)(?:_(?P<end>[1-9]\d*))?(?:[ACGTN]+>[ACGTN]+|[ACGTN]*=|(?:delins|del|dup|ins|inv)[ACGTN0-9]*)",re.I)

class Invalid(Exception): pass
class Unavailable(Exception): pass

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for part in iter(lambda:f.read(1048576),b""): h.update(part)
    return h.hexdigest()

def open_input(p):
    with p.open("rb") as f: compressed=f.read(2)==b"\x1f\x8b"
    return (gzip.open if compressed else open)(p,"rt",newline="",encoding="utf-8-sig")

def read_table(stream):
    comments=[]
    for line in stream:
        if line.startswith("#"):comments.append(line)
        elif line.strip():
            r=csv.reader(itertools.chain([line],stream),delimiter="\t",strict=True)
            hdr=next(r)
            if any(not x.strip() for x in hdr) or len(set(x.upper() for x in hdr))!=len(hdr):raise Invalid("Use distinct nonempty column names.")
            return comments,hdr,r
    raise Invalid("Provide a nonempty tab-separated input table.")

def column(headers,names,required=True):
    for name in names:
        if name in headers:return headers.index(name)
    if required:raise Invalid("Missing required event column: "+names[0])
    return None

def prepare(p,out,a,core):
    count=0
    with open_input(p) as f,out.open("w",newline="",encoding="utf-8") as dest:
        _,hdr,rows=read_table(f);upper=[x.upper() for x in hdr];idx={}
        def take(name,aliases,req=True):
            pos=column(upper,aliases,req)
            if pos is not None:idx[name]=pos
        take("SAMPLE_ID",core.SAMPLE_HEADERS)
        protein=a.query_type in ("HGVSp","HGVSp_Short")
        if a.event_type=="cna" or (a.event_type=="mutation" and protein):take("HUGO_SYMBOL",core.HUGO_HEADERS)
        if a.event_type=="mutation":
            take("NCBI_BUILD",core.REFERENCE_GENOME_HEADERS,False)
            if a.query_type=="Genomic_Change":
                for k in GENOMIC_FIELDS:take(k,[k])
            else:
                take(a.query_type.upper(),[a.query_type.upper(),"ALTERATION"])
            if protein:
                take("VARIANT_CLASSIFICATION",core.CONSEQUENCE_HEADERS,False)
                for k in ("PROTEIN_START","PROTEIN_END","PROTEIN_POSITION"):take(k,[k],False)
        elif a.event_type=="cna":take("ALTERATION",core.CNA_HEADERS)
        else:
            take("GENEA",core.SV_GENEA_HEADER);take("GENEB",core.SV_GENEB_HEADER)
            if a.event_type=="structural":take("SV_TYPE",core.SV_TYPE_HEADER)
        take("ONCOTREE_CODE",core.CANCER_TYPE_HEADERS,False)
        header=list(idx);w=csv.writer(dest,delimiter="\t",lineterminator="\n");w.writerow(header)
        for row in rows:
            if not row:continue
            count+=1
            if len(row)!=len(hdr):raise Invalid("An input row has a different field count from the header.")
            event={k:row[i] for k,i in idx.items()};event["SAMPLE_ID"]="R%d"%count
            for k in ("HUGO_SYMBOL","GENEA","GENEB"):
                if k in event and (not GENE.fullmatch(event[k]) or (a.instance=="demo" and event[k] not in {"BRAF","TP53","ROS1"})):
                    raise Invalid("Supply a valid event gene. Every gene sent to the official public demo must be BRAF, TP53 or ROS1.")
            if event.get("ONCOTREE_CODE") and not TUMOR.fullmatch(event["ONCOTREE_CODE"]):raise Invalid("Supply public OncoTree tumor-type codes.")
            if a.event_type=="mutation":
                if event.get("NCBI_BUILD") and event["NCBI_BUILD"].upper() not in ("GRCH37","GRCH38"):
                    raise Invalid("Use GRCh37 or GRCh38 for the per-row NCBI_BUILD or REFERENCE_GENOME value.")
                if protein:
                    change=event[a.query_type.upper()]
                    if not re.fullmatch(r"(?:p\.)?[A-Za-z*?][A-Za-z0-9_*?=()+.-]{0,149}",change) or not any(ch.isdigit() for ch in change):raise Invalid("Provide a protein HGVS alteration including its residue position.")
                else:
                    build=(event.get("NCBI_BUILD") or a.reference_genome or "GRCh37").upper()
                    if a.query_type=="HGVSg":
                        m=HGVS_GENOME.fullmatch(event["HGVSG"])
                        if not m:raise Invalid("Provide an HGVS genomic substitution, deletion, insertion, duplication or inversion with a genomic reference and 1-based positions.")
                        chrom=m["chr"];start=int(m["start"]);end=int(m["end"] or m["start"])
                    else:
                        chrom=event["CHROMOSOME"]
                        if not re.fullmatch(r"(?:chr)?(?:[0-9]{1,2}|X|Y|M|MT)",chrom,re.I):raise Invalid("Use a standard chromosome name in the MAF Chromosome field.")
                        if not all(re.fullmatch(r"[1-9]\d*",event[k]) for k in ("START_POSITION","END_POSITION")):raise Invalid("Provide positive, 1-based MAF coordinates.")
                        start=int(event["START_POSITION"]);end=int(event["END_POSITION"])
                        if not all(re.fullmatch(r"(?:[ACGTN]+|-)",event[k],re.I) for k in GENOMIC_FIELDS[3:]):
                            raise Invalid("Supply the plus-strand reference allele and both original MAF tumor alleles.")
                    if end<start:raise Invalid("End position must be at least start position for this genomic annotation.")
                    if a.instance=="demo":
                        chrom=DEMO_REFSEQ[build].get(chrom,chrom.removeprefix("chr"))
                        bounds=DEMO_LOCI[build].get(chrom)
                        if bounds is None or not (bounds[0]<=start<=end<=bounds[1]):raise Invalid("The genomic interval is outside BRAF, TP53 and ROS1 on the chosen public demo assembly.")
                if "MUTATION_STATUS" in upper and row[upper.index("MUTATION_STATUS")].strip().lower() not in ("","unknown","somatic"):raise Invalid("This operation accepts somatic protein changes.")
                if event.get("VARIANT_CLASSIFICATION") and event["VARIANT_CLASSIFICATION"] not in CLASS:raise Invalid("Supply a recognized MAF Variant_Classification.")
                for k in ("PROTEIN_START","PROTEIN_END","PROTEIN_POSITION"):
                    if event.get(k) and not re.fullmatch(r"\d+(?:-\d+)?(?:/\d+)?",event[k]):raise Invalid("Supply numeric MAF protein coordinates.")
            elif a.event_type=="cna" and not core.get_cna(event["ALTERATION"],a.gain_loss=="true"):raise Invalid("Use amplification/deletion events or enable --gain-loss for supported gain/loss events.")
            elif a.event_type=="structural" and event["SV_TYPE"].upper() not in ("DELETION","TRANSLOCATION","DUPLICATION","INSERTION","INVERSION","FUSION","UNKNOWN"):raise Invalid("Supply a supported structural event class.")
            w.writerow(event.values())
    if not count:raise Invalid("Provide at least one event.")
    return header,count

def guard(requests,host,endpoint):
    os.environ["NETRC"] = os.devnull  # Select authentication only through the explicit local token file.
    send=requests.sessions.Session.send
    counts={}
    delivered=[0]
    def protected(session,req,**kwargs):
        u=urlsplit(req.url)
        if u.scheme!="https" or u.netloc!=host or u.path not in (endpoint,"/api/v1/info") or req.method not in ("GET","POST"):
            raise Invalid("The original client attempted a destination outside the selected OncoKB service.")
        # Wire body is generated solely from prepare()'s controlled fields. Reject any specimen identifiers.
        if req.body:
            body=json.loads(req.body)
            allowed={"gene","geneA","geneB","alteration","tumorType","referenceGenome","consequence","proteinStart","proteinEnd","structuralVariantType","functionalFusion","genomicLocation","hgvsg","copyNameAlterationType","copyNumberAlterationType"}
            if not isinstance(body,list) or any(not isinstance(x,dict) or set(x)-allowed for x in body):raise Invalid("Blocked unexpected request fields before transmission.")
        kwargs["allow_redirects"]=False
        resp=send(session,req,**kwargs)
        key=(req.method,u.path,resp.status_code);counts[key]=counts.get(key,0)+1
        if resp.status_code in (401,403):raise Unavailable("The chosen instance denied access. Verify your approved license and renew the private token.")
        if 300<=resp.status_code<400:raise Unavailable("The selected instance redirected the request. Check the official HTTPS service.")
        if resp.status_code==200 and u.path==endpoint:
            answer=resp.json()
            if req.method=="POST" and isinstance(answer,list): delivered[0]+=len(answer)
            elif req.method=="GET" and isinstance(answer,dict) and isinstance(answer.get("query"),dict): delivered[0]+=1
        return resp
    requests.sessions.Session.send=protected
    return counts,delivered

def merge(path,raw,dest,query_header,n):
    annotated=total=0
    with open_input(path) as src,raw.open(encoding="utf-8",newline="") as f,dest.open("w",encoding="utf-8",newline="") as out:
        comments,head,rows=read_table(src);_,names,returned=read_table(f)
        k=len(query_header);fields=names[k:]
        if [h.upper() for h in names[:k]]!=query_header or not {"ANNOTATED","ONCOGENIC","GENE_IN_ONCOKB"}.issubset(fields):raise Invalid("The original result does not contain the expected annotation schema.")
        if set(x.upper() for x in head)&set(x.upper() for x in fields):raise Invalid("Remove pre-existing annotation fields that overlap this result.")
        out.writelines(comments);w=csv.writer(out,delimiter="\t",lineterminator="\n");w.writerow(head+fields)
        for row,r in itertools.zip_longest((row for row in rows if row),returned):
            total+=1
            if row is None or r is None or len(r)!=len(names) or r[0]!="R%d"%total:raise Invalid("The original output cannot be reconciled to local input row order.")
            annotated+=int(r[names.index("ANNOTATED")].lower()=="true");w.writerow(row+r[k:])
    if total!=n:raise Invalid("Input and output row counts disagree.")
    return annotated,len(fields)

def run(a):
    script=Path(a.annotator);name,digest=FILES[a.event_type]
    if script.is_dir():script=script/name
    corefile=script.parent/"AnnotatorCore.py"
    if script.name!=name or not script.is_file() or sha(script)!=digest or not corefile.is_file() or sha(corefile)!=CORE:raise Unavailable("Install official oncokb-annotator v4.1.0. Point --annotator to its release directory or the selected event script.")
    if a.tumor_type and not TUMOR.fullmatch(a.tumor_type):raise Invalid("Use a public OncoTree tumor-type code.")
    if a.instance=="demo" and a.token_file:raise Invalid("The public demo accepts no private token file.")
    token=""
    if a.instance=="licensed":
        if not a.token_file or not Path(a.token_file).is_file():raise Unavailable("Provide --token-file for the approved use. Obtain licensed API access at oncokb.org/dataAccess.")
        f=Path(a.token_file)
        if f.stat().st_size>16384:raise Invalid("Provide a file containing a single private token.")
        token=f.read_text(encoding="utf-8").strip()
        if not token or not all(33<=ord(c)<=126 for c in token):raise Unavailable("Supply one valid private token in --token-file.")
    try:
        import requests
        spec=importlib.util.spec_from_file_location("AnnotatorCore",corefile);core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
    except ImportError:raise Unavailable("Use Python with the official requests and urllib3 dependencies installed.")
    out=Path(a.out);src=Path(a.input);host=HOSTS[a.instance];url="https://"+host;ep_name=ENDPOINT[a.event_type]
    if a.event_type=="mutation":ep_name={"HGVSg":"mutations/byHGVSg","Genomic_Change":"mutations/byGenomicChange"}.get(a.query_type,ep_name)
    ep="/api/v1/annotate/"+ep_name
    with tempfile.TemporaryDirectory(prefix=".source-",dir=out) as work:
        query=Path(work)/"query.tsv";raw=Path(work)/"raw.tsv";header,n=prepare(src,query,a,core)
        met,delivered=guard(requests,host,ep);info={}
        logging.disable(logging.CRITICAL)
        try:
            res=requests.get(url+"/api/v1/info",timeout=(10,25),headers={"Authorization":"Bearer "+token} if token else {})
            if res.ok:
                for k,v in res.json().items():
                    if k in ("dataVersion","apiVersion","appVersion") and isinstance(v,dict):info[k]={key:v[key] for key in ("version","date") if key in v}
        except requests.RequestException:pass
        core.setoncokbbaseurl(url);core.setoncokbapitoken(token or "public-demo")
        args=(str(query),str(raw),"",a.tumor_type or "",{})
        # Same processing functions as the stock scripts, without their expiry preflight that embeds a secret in a URL.
        with open(os.devnull,"w") as sink,contextlib.redirect_stdout(sink),contextlib.redirect_stderr(sink):
            if a.event_type=="mutation":
                ref=core.ReferenceGenome[a.reference_genome.upper()] if a.reference_genome else None
                core.processalterationevents(*args,False,core.QueryType[a.query_type.upper()],ref,False)
            elif a.event_type=="cna":core.process_cna_data(*args,False,a.gain_loss=="true",core.CNA_FILE_FORMAT_INDIVIDUAL)
            elif a.event_type=="structural":core.process_sv(*args,False)
            else:core.process_fusion(*args,None,False)
        if not any(path==ep and st==200 for _,path,st in met):raise Unavailable("The original client received no successful annotation response. Verify the selected service and retry.")
        if delivered[0]!=n:raise Unavailable("The upstream service did not return a response for every event. Check availability and retry the complete operation.")
        annotated,cols=merge(src,raw,out/"annotated.tsv",header,n)
    report=dict(annotator_version="4.1.0",event_type=a.event_type,instance=a.instance,host=host,rows=n,annotated_rows=annotated,annotation_columns=cols,versions=info,input_sha256=sha(src),output_sha256=sha(out/"annotated.tsv"),requests=[dict(method=m,endpoint=p,status=st,count=ct) for (m,p,st),ct in met.items()])
    (out/"runtime.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for key in ("input","out","instance","event-type","annotator","gain-loss","query-type"):p.add_argument("--"+key,required=True)
    for key in ("token-file","reference-genome","tumor-type"):p.add_argument("--"+key)
    try:run(p.parse_args())
    except Invalid as e:print(str(e),file=sys.stderr);sys.exit(2)
    except Unavailable as e:print(str(e),file=sys.stderr);sys.exit(3)
    except Exception as e:
        # Third-party exception text may contain input information or authentication material.
        cls=type(e).__name__
        if cls in {"ConnectionError","RetryError","ReadTimeout","SSLError","ConnectTimeout","ProxyError"}:
            print("The selected HTTPS service is unavailable. Check network access and the official instance.",file=sys.stderr);sys.exit(3)
        print("Original annotation failed ("+cls+"). Verify the tabular input, pinned original client and API availability.",file=sys.stderr);sys.exit(2)
