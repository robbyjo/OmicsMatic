/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;

import org.apache.commons.csv.CSVRecord;
import org.jlinalg.genetics.HardcallLd;
import org.jlinalg.genetics.PlinkBedDataset;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Intersect study markers and combine within-group signed LD in effect-allele order. */
final class SusieMetaLd {
    private SusieMetaLd() {}

    static final String HELP = """
        susie-tools meta-ld --input SUMMARY.tsv --study-n N1,N2 --bfile PREFIX
          --groups GROUPS.tsv --weights WEIGHTS.tsv --genome-build GRCh37|GRCh38
          --chr N --center-bp POS[,POS] --radius-bp N --out NEW
          [--unusable fail|exclude] [--ld-format tsv|plink2]
        Include variant_id chr pos effect other panel_id beta standard_error and the
        named sample counts. Supply groups (fid iid group) and weights (group cases
        controls OR group effective_n). Two positions specify a midpoint.
        Check selection.tsv and weights.tsv before fitting. See docs/literature/meta-ld.md.
        """;
    private static final Set<String> OPTIONS = Set.of("input","study-n","bfile","groups","weights",
            "genome-build","chr","center-bp","radius-bp","out","unusable","ld-format");
    private static final List<String> CORE = List.of("variant_id","chr","pos","effect","other","panel_id",
            "beta","standard_error");
    private static final Runnable CHECK = () -> {
        if (Thread.currentThread().isInterrupted()) throw new IllegalStateException("LD calculation interrupted");
    };
    private record Site(String id,int pos,String effect,String other,String marker,double z) {}
    private record Person(String fid,String iid) {}
    private record Stratum(String group,HardcallLd.Frame frame,double weight) {}
    private record Aligned(Site site,int direction,HardcallLd.Calls[] calls) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("susie-tools","meta-ld",opts,out,err,
                    (dir,manifest,warnings) -> build(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". Review susie-tools meta-ld --help.");
            return 2;
        }
    }

    private static String token(CSVRecord r,String key) throws IOException {
        String value = field(r,key);
        if (value.length()>1024 || value.chars().anyMatch(c -> Character.isWhitespace(c)
                || Character.isISOControl(c) || c=='"')) throw new IOException("Invalid "+key+" at record "+r.getRecordNumber());
        return value;
    }

    private static int chromosome(String value) throws IOException {
        int chr = positive(value,"chr");
        if (chr>22 || !Integer.toString(chr).equals(value)) throw new IOException("Use human autosomes 1 to 22");
        return chr;
    }

    private static Map<String,Double> weights(Pin pin,Map<String,Object> manifest) throws IOException {
        var result = new LinkedHashMap<String,Double>();
        try (var reader = open(pin.path(),"group")) {
            var columns = reader.getHeaderNames();
            boolean counts = columns.equals(List.of("group","cases","controls"));
            if (!counts && !columns.equals(List.of("group","effective_n")))
                throw new IOException("Use group cases controls or group effective_n in that order");
            manifest.put("weight_method",counts ? "4*cases*controls/(cases+controls)" : "supplied_effective_n");
            for (var row : reader) {
                String name = token(row,"group");
                double n;
                if (counts) {
                    double a = positive(field(row,"cases"),"cases"), b = positive(field(row,"controls"),"controls");
                    n = 4*a*b/(a+b);
                } else {
                    n = SusieWorkflowFiles.number(field(row,"effective_n"));
                }
                if (n<=0 || name.equals(".") || result.putIfAbsent(name,n)!=null)
                    throw new IOException("Use unique group names with positive effective sizes");
            }
        }
        if (result.isEmpty()) throw new IOException("No group weights");
        return result;
    }

    private static List<Stratum> frames(PlinkBedDataset bed,Pin groups,Map<String,Double> weights,
                                      Path dir,List<String> warnings) throws IOException {
        var lookup = new HashMap<Person,Integer>();
        var samples = bed.samples();
        for (int i=0;i<samples.size();i++) {
            var s=samples.get(i);
            lookup.put(new Person(s.familyId(),s.individualId()),i);
        }
        var selected = new LinkedHashMap<String,List<Integer>>();
        weights.keySet().forEach(k -> selected.put(k,new ArrayList<>()));
        int relatives=0;
        try (var reader=open(groups.path(),"fid","iid","group")) {
            for (var r : reader) {
                String name=token(r,"group");
                if (!selected.containsKey(name)) throw new IOException("No weight for group "+name);
                Integer i=lookup.remove(new Person(token(r,"fid"),token(r,"iid")));
                if (i==null) throw new IOException("Unknown or repeated FID/IID at group record "+r.getRecordNumber());
                if (!samples.get(i).founder()) relatives++;
                selected.get(name).add(i);
            }
        }
        if (relatives>0) warnings.add("WARNING. Explicit group selection includes "+relatives
                +" nonfounder records. Check relatedness and reference selection.");
        double total = weights.values().stream().mapToDouble(Double::doubleValue).sum();
        if (!Double.isFinite(total)) throw new IOException("Effective size sum overflow");
        var result = new ArrayList<Stratum>();
        try (var out=output(dir,"weights.tsv","group","samples","effective_n","weight")) {
            for (var entry : weights.entrySet()) {
                String name=entry.getKey();
                int[] ids=selected.get(name).stream().mapToInt(Integer::intValue).toArray();
                if (ids.length<2) throw new VariantScoreAnalysis.Unavailable("Need at least two samples for "+name);
                double w=entry.getValue()/total;
                if (w<=0) throw new IOException("Underflow in normalized weight for "+name);
                var frame=HardcallLd.frame(name,samples.size(),ids,HardcallLd.Limits.defaults(),CHECK);
                result.add(new Stratum(name,frame,w));
                out.printRecord(name,ids.length,entry.getValue(),w);
            }
        }
        return result;
    }

    private static List<Site> intersect(Pin input,Map<String,String> opts,int chr,
                        VariantScoreAnalysis.TableWriter audit,Map<String,Object> manifest) throws IOException {
        List<String> cols=List.of(required(opts,"study-n").split(",",-1));
        if (new HashSet<>(cols).size()!=cols.size() || !Collections.disjoint(cols,CORE)
                || cols.stream().anyMatch(String::isBlank)) throw new IOException("Choose distinct sample count columns");
        var centers=required(opts,"center-bp").split(",",-1);
        if (centers.length>2) throw new IOException("Specify a position or two positions for a midpoint");
        long doubled=(long)positive(centers[0],"center-bp")+positive(centers[centers.length-1],"center-bp");
        long radius=Integer.parseInt(required(opts,"radius-bp"));
        if (radius<0) throw new IOException("Use a nonnegative radius in bp");
        manifest.put("window_first_bp",Math.max(1L,(doubled+1)/2-radius));
        manifest.put("window_last_bp",doubled/2+radius);
        manifest.put("study_sample_columns",cols);
        var names=new ArrayList<>(CORE);
        names.addAll(cols);
        var sites=new ArrayList<Site>();
        var ids=new HashSet<String>();
        var panelIds=new HashSet<String>();
        int scanned=0,inRegion=0,notShared=0;
        try (var reader=open(input.path(),names.toArray(String[]::new))) {
            for (var r:reader) {
                scanned++;
                if (chromosome(field(r,"chr"))!=chr) continue;
                int pos=positive(field(r,"pos"),"pos");
                if (Math.abs(2L*pos-doubled)>2*radius) continue;
                inRegion++;
                String id=token(r,"variant_id"), marker=token(r,"panel_id");
                if (id.equals(".") || !ids.add(id)) throw new IOException("Missing or duplicate variant_id "+id);
                var absent=new ArrayList<String>();
                for (String col:cols) {
                    String n=r.get(col);
                    if (n.isEmpty() || n.equals("NA") || n.equals(".") || n.equals("0")) absent.add(col);
                    else positive(n,col);
                }
                if (!absent.isEmpty()) {
                    notShared++;
                    audit.printRecord(id,pos,marker,"NOT_SHARED",String.join(",",absent),"NA");
                    continue;
                }
                String effect=token(r,"effect"), other=token(r,"other");
                if (effect.equals(other) || !effect.matches("[ACGT]+") || !other.matches("[ACGT]+"))
                    throw new IOException("Use distinct upper-case DNA alleles for "+id);
                if (!marker.equals(".") && !panelIds.add(marker)) throw new IOException("Repeated panel_id "+marker);
                double se=SusieWorkflowFiles.number(field(r,"standard_error"));
                double beta=SusieWorkflowFiles.number(field(r,"beta"));
                double z=beta/se;
                if (!(se>0) || !Double.isFinite(z) || (beta!=0 && z==0)) throw new IOException("Check beta and standard_error at "+id);
                sites.add(new Site(id,pos,effect,other,marker,z));
                if (sites.size()>5000) throw new IOException("More than 5000 shared variants in the window");
            }
        }
        manifest.put("scanned",scanned);
        manifest.put("in_window",inRegion);
        manifest.put("not_shared",notShared);
        manifest.put("shared",sites.size());
        return sites;
    }

    private static List<Aligned> align(PlinkBedDataset bed,List<Stratum> frames,List<Site> sites,int chr,
               boolean exclude,VariantScoreAnalysis.TableWriter audit,List<String> warnings) throws IOException {
        var markers = new HashMap<String,PlinkBedDataset.Variant>();
        for (var v:bed.selectedVariants()) markers.put(v.id(),v);
        var result = new ArrayList<Aligned>();
        int palindromes=0;
        for (Site site:sites) {
            var calls=new HardcallLd.Calls[frames.size()];
            var issues=new ArrayList<String>();
            int direction=0;
            if (site.marker.equals(".")) {
                issues.add("NO_PANEL_MATCH");
            } else {
                var v=markers.get(site.marker);
                if (v.position()!=site.pos || !v.chromosome().equals(Integer.toString(chr)))
                    throw new IOException("BIM coordinate mismatch for "+site.id);
                if (v.allele1().equals(site.effect) && v.allele2().equals(site.other)) direction=1;
                else if (v.allele2().equals(site.effect) && v.allele1().equals(site.other)) direction=-1;
                else throw new IOException("Resolve allele mismatch for "+site.id+" on the same strand and build");
                if (Set.of("AT","TA","GC","CG").contains(site.effect+site.other)) palindromes++;
                var bytes=bed.readPackedRow(v);
                for (int g=0;g<frames.size();g++) {
                    var group=frames.get(g);
                    var c=HardcallLd.encode(group.frame,bytes,CHECK);
                    if (c.frequencies().missing()!=0) issues.add(group.group+"=MISSING_CALLS");
                    else if (HardcallLd.pair(c,c,CHECK).status()!=HardcallLd.Status.DEFINED)
                        issues.add(group.group+"=CONSTANT");
                    calls[g]=c;
                }
            }
            if (!issues.isEmpty()) {
                String why=String.join(",",issues);
                if (!exclude) throw new IOException("Unusable marker "+site.id+" ("+why+"). Check calls or use --unusable exclude");
                audit.printRecord(site.id,site.pos,site.marker,"EXCLUDED",why,"NA");
            } else {
                audit.printRecord(site.id,site.pos,site.marker,"KEPT","OK",direction);
                result.add(new Aligned(site,direction,calls));
            }
        }
        if (sites.size()!=result.size()) warnings.add("WARNING. Excluded "+(sites.size()-result.size())
                +" shared markers from all groups. Review panel matches, missing calls and constant dosages in selection.tsv.");
        if (palindromes>0) warnings.add("WARNING. "+palindromes+" strand-ambiguous SNPs matched by allele labels. "
                +"Confirm both inputs use the same reference strand.");
        return result;
    }

    private static double[][] combine(List<Aligned> sites,List<Stratum> groups) throws IOException {
        int n=sites.size();
        var ld=new double[n][n];
        for (int i=0;i<n;i++) {
            var a=sites.get(i);
            ld[i][i]=1;
            for (int j=0;j<i;j++) {
                var b=sites.get(j);
                double r=0;
                for (int g=0;g<groups.size();g++) {
                    var pair=HardcallLd.pair(a.calls[g],b.calls[g],CHECK);
                    r+=groups.get(g).weight*pair.correlation();
                }
                if (!Double.isFinite(r) || Math.abs(r)>1+1e-12) throw new IOException("Undefined correlation at "+a.site.id);
                ld[i][j]=ld[j][i]=a.direction*b.direction*Math.max(-1,Math.min(1,r));
            }
        }
        return ld;
    }

    private static void write(Path dir,List<Aligned> rows,double[][] ld,String format) throws IOException {
        var ids=rows.stream().map(r -> r.site.id).toList();
        try (var table=output(dir,"variants.tsv","variant_id","z")) {
            for (var s:rows) table.printRecord(s.site.id,s.site.z);
        }
        if (format.equals("plink2")) {
            String name="ld.unphased.vcor1.bin";
            Files.write(dir.resolve(name+".vars"),ids);
            try (var out=new BufferedOutputStream(Files.newOutputStream(dir.resolve(name)))) {
                ByteBuffer buffer=ByteBuffer.allocate(8*rows.size()).order(ByteOrder.LITTLE_ENDIAN);
                for (double[] row:ld) {
                    buffer.clear();
                    for (double value:row) buffer.putDouble(value);
                    out.write(buffer.array());
                }
            }
        } else {
            try (var out=Files.newBufferedWriter(dir.resolve("ld.tsv"))) {
                out.write("variant_id\t"+String.join("\t",ids)+"\n");
                for (int i=0;i<ld.length;i++) {
                    out.write(ids.get(i));
                    for (double v:ld[i]) {
                        out.write('\t');
                        out.write(Double.toString(v));
                    }
                    out.write('\n');
                }
            }
        }
    }

    private static void build(Map<String,String> opts,Path dir,Map<String,Object> manifest,
                              List<String> warnings) throws Exception {
        if (!Set.of("GRCh37","GRCh38").contains(required(opts,"genome-build")))
            throw new IOException("Declare GRCh37 or GRCh38");
        int chr=chromosome(required(opts,"chr"));
        String format=opts.getOrDefault("ld-format","tsv"), policy=opts.getOrDefault("unusable","fail");
        if (!Set.of("tsv","plink2").contains(format) || !Set.of("fail","exclude").contains(policy))
            throw new IOException("Check --ld-format tsv|plink2 and --unusable fail|exclude");
        var files=new LinkedHashMap<String,Pin>();
        for (String key:List.of("input","groups","weights")) files.put(key,input(opts,key));
        Path prefix=Path.of(required(opts,"bfile"));
        for (String ext:List.of("bed","bim","fam")) files.put(ext,Pin.read(Path.of(prefix+"."+ext)));
        var hashes=new LinkedHashMap<String,String>();
        files.forEach((k,v) -> hashes.put(k,v.sha256()));
        manifest.put("input_sha256",hashes);
        manifest.put("ld_format",format);
        manifest.put("unusable_policy",policy);
        var mix=weights(files.get("weights"),manifest);
        try (var audit=output(dir,"selection.tsv","variant_id","pos","panel_id","status","reason","a1_sign")) {
            var sites=intersect(files.get("input"),opts,chr,audit,manifest);
            if (sites.size()<2) throw new VariantScoreAnalysis.Unavailable("Fewer than two shared markers. Check interval and cohort counts");
            var ids=new HashSet<String>();
            for (Site site:sites) if (!site.marker.equals(".")) ids.add(site.marker);
            try (var bed=PlinkBedDataset.open(prefix,ids)) {
                var strata=frames(bed,files.get("groups"),mix,dir,warnings);
                long n=sites.size();
                long bytes=8*n*n+n*(256L*strata.size()+bed.samples().size()/2L+1024);
                Runtime runtime=Runtime.getRuntime();
                if (bytes>runtime.maxMemory()-runtime.totalMemory()+runtime.freeMemory())
                    throw new IOException("Insufficient heap for LD calculation. Increase -Xmx or reduce window size");
                var selected=align(bed,strata,sites,chr,policy.equals("exclude"),audit,warnings);
                manifest.put("kept",selected.size());
                if (selected.size()<2) throw new VariantScoreAnalysis.Unavailable(
                        "Fewer than two usable shared variants. Review reference coverage and within-group variation");
                write(dir,selected,combine(selected,strata),format);
            }
        }
        for (var pin:files.values()) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during LD calculation");
        }
    }
}
