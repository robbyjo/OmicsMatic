/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.pipeline.BgenVariantSource;
import org.jlinalg.pipeline.VariantBlock;
import org.jlinalg.pipeline.VariantRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Quality control on previously imputed human autosomal panels. */
final class ImputedPanelCli {
    private ImputedPanelCli() {}
    static final String HELP = """
            imputed-panel mfi --input UKB.mfi --chrom 1..22 --out NEW
              Screen a headerless eight-column UK Biobank release using reported MAF >0.01
              and INFO >0.7 (R040). Keep the SNP identifier distinct from the rsID.
            imputed-panel qc --input panels.tsv --profile r040-ukb|r038-hrc|r038-topmed|p250-ukb
              --id-field snpid|rsid [--maf-source panel|dosage] [--sample Oxford.sample]
              [--omit IID_FILE] [--hard-gap 0.1] --out NEW
              Supply chrom, bgen, mfi columns in a TSV manifest. Use one row per shard.
              MFI order, selected ID, position and allele order must match the BGEN.
              Supply --maf-source for R038 and R040. Omit it for P250, which uses external
              INFO >0.7. Check P250 MAC and approximate Firth settings in bt-java.
              Provide all shards together for R038 sample missingness. --hard-gap is required
              for R038. It is the permitted absolute distance to the nearest integer dosage.
              Read samples.tsv, variants.tsv and any WARNINGS.md before using keep.tsv
              and extract.txt. Use --panel-qc DIR with a matching BGEN shard in regenie-tools.
              This command does not run imputation or submit cloud jobs.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!Set.of("qc","mfi").contains(args[0])) throw new IllegalArgumentException("Use qc or mfi");
            boolean mfi=args[0].equals("mfi");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),mfi
                    ? Set.of("input","out","chrom")
                    : Set.of("input","out","profile","id-field","maf-source","sample","omit","hard-gap"));
            return VariantScoreAnalysis.execute("imputed-panel",args[0],opts,out,err,
                    (dir,meta,warnings) -> analyze(opts,mfi,dir,meta,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See imputed-panel --help.");
            return 2;
        }
    }

    private static String option(Map<String,String> opts, String key, String... choices) throws IOException {
        String value=FollowupSupport.required(opts,key);
        if (!List.of(choices).contains(value)) throw new IOException("Select --"+key+" from "+Arrays.toString(choices));
        return value;
    }

    private static int chromosome(String raw) throws IOException {
        if (!raw.matches("(?:chr)?0?(?:[1-9]|1[0-9]|2[0-2])"))
            throw new IOException("Expected a human autosome from 1 to 22. Found "+raw);
        return Integer.parseInt(raw.replace("chr",""));
    }

    private static String id(String x) throws IOException {
        if (x.isBlank() || x.equals(".") || x.equals("NA") || x.chars().anyMatch(Character::isWhitespace))
            throw new IOException("Expected an unambiguous, nonmissing identifier without whitespace");
        return x;
    }

    private record Metric(String key, String rs, long pos, String ref, String alt, BigDecimal maf, BigDecimal info) {}
    private static BigDecimal metric(String value, boolean maf) throws IOException {
        if (value.equals("NA") || value.equals(".")) return null;
        BigDecimal d;
        try { d=new BigDecimal(value); }
        catch (NumberFormatException e) { throw new IOException("Invalid MFI number "+value); }
        if ((maf && d.signum()<0) || d.compareTo(maf ? HALF : BigDecimal.ONE)>0)
            throw new IOException("Check MFI fields. MAF must be in [0,0.5] and INFO must be at most one");
        return d;
    }

    private static Metric metricRow(String row, long index) throws IOException {
        String[] t=row.strip().split("\\s+");
        if (t.length!=8) throw new IOException("Expected eight headerless MFI fields at row "+index);
        int pos=positive(t[2],"MFI position");
        if (t[3].equals(t[4]) || t[3].equals(".") || t[4].equals("."))
            throw new IOException("Expected two distinct alleles at MFI row "+index);
        BigDecimal maf=metric(t[5],true);
        if (maf!=null && !t[6].equals(t[3]) && !t[6].equals(t[4]) && !t[6].equals("NA") && !t[6].equals("."))
            throw new IOException("Minor allele is absent from allele pair at MFI row "+index);
        return new Metric(id(t[0]),t[1],pos,t[3],t[4],maf,metric(t[7],false));
    }

    private static final BigDecimal HALF=new BigDecimal("0.5");
    private static final BigDecimal UK_INFO=new BigDecimal("0.7"), OTHER_INFO=new BigDecimal("0.3");
    private static final BigDecimal UK_MAF=new BigDecimal("0.01"), OTHER_MAF=new BigDecimal("0.0001");

    private static final class Cohort {
        List<String> ids;
        List<String> families;
        long[] missing;
        boolean[] usable;
        long variants;
        int kept;
        void set(List<String> names, List<String> fam) throws IOException {
            if (names.isEmpty() || new HashSet<>(names).size()!=names.size())
                throw new IOException("Provide unique sample IDs in genotype order");
            for (String s:names) id(s);
            ids=names;
            families=fam;
            missing=new long[ids.size()];
            usable=new boolean[ids.size()];
            Arrays.fill(usable,true);
        }
        void readSample(Pin file) throws IOException {
            var names=new ArrayList<String>();
            var fam=new ArrayList<String>();
            try (var in=FollowupSupport.textReader(file.path())) {
                String h=in.readLine(), types=in.readLine();
                if (h==null || types==null || !h.strip().matches("ID_1\\s+ID_2(?:\\s+.*)?")
                        || !types.strip().matches("0\\s+0(?:\\s+.*)?"))
                    throw new IOException("Expected Oxford .sample with ID_1 ID_2 followed by the type row");
                int width=h.strip().split("\\s+").length;
                if (types.strip().split("\\s+").length!=width) throw new IOException("Inconsistent Oxford header");
                for (String line;(line=in.readLine())!=null;) {
                    String[] x=line.strip().split("\\s+");
                    if (x.length!=width) throw new IOException("Check Oxford sample row "+(names.size()+3));
                    fam.add(id(x[0]));names.add(id(x[1]));
                }
            }
            file.check();
            set(names,fam);
        }
        boolean matches(List<String> names, boolean oxford) {
            if (ids.equals(names)) return true;
            if (!oxford || ids.size()!=names.size()) return false;
            for (int i=0; i<ids.size(); i++) {
                if (!names.get(i).equals(families.get(i)+"_"+ids.get(i))) return false;
            }
            return new HashSet<>(names).size()==names.size();
        }
        void omit(Pin file) throws IOException {
            var excluded=new HashSet<String>();
            try (var in=FollowupSupport.textReader(file.path())) {
                for (String line;(line=in.readLine())!=null;)
                    if (!excluded.add(id(line))) throw new IOException("Duplicate omitted sample");
            }
            for (int i=0;i<ids.size();i++) if (excluded.remove(ids.get(i))) usable[i]=false;
            if (!excluded.isEmpty()) throw new IOException("At least one omitted sample was absent from the panel");
            file.check();
        }
        void finish(Path dir, boolean uk) throws IOException {
            try (var summary=Files.newBufferedWriter(dir.resolve("samples.tsv"));
                 var keep=Files.newBufferedWriter(dir.resolve("keep.tsv"))) {
                summary.write("fid\tiid\thard_missing\tmarkers\tdecision\n");
                for (int i=0;i<ids.size();i++) {
                    String pair=families.get(i)+"\t"+ids.get(i);
                    String why=!usable[i] ? "omitted" : !uk && missing[i]*20>=variants ? "missing_ge_0.05" : "keep";
                    usable[i]=why.equals("keep");
                    if (usable[i]) { keep.write(pair+"\n");kept++; }
                    summary.write(pair+"\t"+(uk?"NA":missing[i])+"\t"+variants+"\t"+why+"\n");
                }
            }
            if (kept==0) throw new VariantScoreAnalysis.Unavailable("No eligible samples. Check the roster and panel scope");
        }
    }

    private record Panel(int chrom, Pin mfi, Pin bgen, BgenVariantSource source) {}
    private static int hard(double x, double gap) {
        if (Double.isNaN(x)) return -1;
        int nearest=(int)Math.round(x);
        return Math.abs(x-nearest)<=gap ? nearest : -1;
    }
    private static void diploid(VariantRecord v) throws IOException {
        for (byte x:v.genotypeMetadata().observedPloidies())
            if (x!=2) throw new IOException("Expected diploid autosomal observations for "+v.id());
    }
    private static void countMissing(Panel panel, Cohort c, double gap) throws IOException {
        try (var reader=panel.source.open(null)) {
            for (VariantBlock block;(block=reader.read(1))!=null;) {
                VariantRecord v=block.variants().get(0);
                diploid(v);
                double[] d=v.dosages();
                for (int i=0;i<d.length;i++) if (hard(d[i],gap)<0) c.missing[i]++;
            }
        }
        panel.bgen.check();
    }

    private record Rule(boolean uk, boolean rs, String mafSource, double gap) {}
    private static final class Results {
        final Set<String> identifiers=new HashSet<>();
        long tested,kept,unknown;
        void row(Panel panel, Metric m, VariantRecord v, Cohort c, Rule rule,
                 BufferedWriter details, BufferedWriter extract) throws IOException {
            String key=rule.rs?id(m.rs):m.key;
            if (!identifiers.add(key))
                throw new IOException("Repeated selected identifier "+key+". Use a unique, matching identifier or resolve duplicates before filtering");
            int observed=0, n0=0, n1=0, n2=0;
            double sum=0, compensation=0;
            List<String> reasons=new ArrayList<>();
            if (v!=null) {
                if (chromosome(v.chromosome())!=panel.chrom || !v.id().equals(key) || v.position()!=m.pos
                        || !v.referenceAllele().equals(m.ref) || !v.alternateAllele().equals(m.alt))
                    throw new IOException("BGEN and MFI disagree at "+key+". Check chromosome, ID field, position, allele order and row order");
                if (rule.uk) diploid(v);
                double[] d=v.dosages();
                for (int i=0;i<d.length;i++) {
                    if (!c.usable[i] || Double.isNaN(d[i])) continue;
                    if (!(d[i]>=0 && d[i]<=2)) throw new IOException("Invalid BGEN dosage for "+key);
                    double adjusted=d[i]-compensation, next=sum+adjusted;
                    compensation=(next-sum)-adjusted;
                    sum=next;
                    observed++;
                    if (!rule.uk) switch (hard(d[i],rule.gap)) {
                        case 0 -> n0++;
                        case 1 -> n1++;
                        case 2 -> n2++;
                        default -> { }
                    }
                }
                if (observed==0) reasons.add("no_dosages");
            }
            double doseMaf=observed==0?Double.NaN:Math.min(sum,2.0*observed-sum)/(2.0*observed);
            if (m.info==null) reasons.add("missing_info");
            else if (m.info.compareTo(rule.uk ? UK_INFO : OTHER_INFO)<=0) reasons.add("info");
            boolean missing=m.info==null;
            if (!rule.mafSource.equals("none")) {
                BigDecimal maf=rule.mafSource.equals("dosage") ? (observed==0?null:BigDecimal.valueOf(doseMaf)) : m.maf;
                if (maf==null) {
                    reasons.add("missing_maf");
                    missing=true;
                } else if (maf.compareTo(rule.uk ? UK_MAF : OTHER_MAF)<=0) reasons.add("maf");
            }
            if (missing) unknown++;
            String calls="NA\tNA\tNA\tNA\tNA";
            if (!rule.uk) {
                int absent=c.kept-n0-n1-n2;
                if (10L*absent>=c.kept) reasons.add("hard_missing");
                double hwe=org.jlinalg.genetics.HardyWeinberg.exactStrict(n0,n1,n2);
                if (!(hwe>1e-8)) reasons.add("hwe");
                calls=n0+"\t"+n1+"\t"+n2+"\t"+absent+"\t"+(Double.isNaN(hwe)?"NA":hwe);
            }
            if (reasons.isEmpty()) { extract.write(key+"\n");kept++; }
            tested++;
            details.write(panel.chrom+"\t"+m.key+"\t"+m.rs+"\t"+m.pos+"\t"+m.ref+"\t"+m.alt+"\t"
                    +(m.info==null?"NA":m.info)+"\t"+(m.maf==null?"NA":m.maf)+"\t"+(observed==0?"NA":doseMaf)
                    +"\t"+(v==null?"NA":observed)+"\t"+calls+"\t"+(reasons.isEmpty()?"keep":String.join(",",reasons))+"\n");
        }
        void screen(List<Panel> panels, Path dir, Cohort c, Rule rule) throws IOException {
            try (var details=Files.newBufferedWriter(dir.resolve("variants.tsv"));
                 var extract=Files.newBufferedWriter(dir.resolve("extract.txt"))) {
                details.write("chrom\tsnpid\trsid\tposition\tallele1\tallele2\tinfo\tpanel_maf\tdosage_maf\tobserved\thom1\thet\thom2\thard_missing\thwe\tdecision\n");
                for (Panel panel:panels) {
                    try (var in=FollowupSupport.textReader(panel.mfi.path());
                         var gen=panel.source==null?null:panel.source.open(null)) {
                        long index=0;
                        for (String line;(line=in.readLine())!=null;) {
                            Metric m=metricRow(line,++index);
                            VariantBlock block=gen==null?null:gen.read(1);
                            if (gen!=null && block==null) throw new IOException("More MFI than BGEN variants");
                            row(panel,m,block==null?null:block.variants().get(0),c,rule,details,extract);
                        }
                        if (gen!=null && gen.read(1)!=null) throw new IOException("More BGEN than MFI variants");
                    }
                    panel.mfi.check();
                    if (panel.bgen!=null) panel.bgen.check();
                }
            }
        }
    }

    private static void bridge(Path dir, List<Panel> panels, String profile, String idField,
                               String mafSource, Pin sample) throws IOException {
        // Hash each completed selection once. An empty extract is valid when every site failed QC.
        String shared=String.join("\t",profile,idField,mafSource,sample==null?"NA":sample.sha256(),
                FollowupSupport.hash(dir.resolve("samples.tsv")),FollowupSupport.hash(dir.resolve("variants.tsv")),
                FollowupSupport.hash(dir.resolve("keep.tsv")),FollowupSupport.hash(dir.resolve("extract.txt")));
        try (var out=Files.newBufferedWriter(dir.resolve("panel-bridge.tsv"))) {
            out.write("chrom\tvariants\tbgen_sha256\tmfi_sha256\tprofile\tid_field\tmaf_source\tsample_sha256"
                    +"\tsamples_sha256\tvariants_sha256\tkeep_sha256\textract_sha256\n");
            for (Panel panel:panels) {
                out.write(panel.chrom+"\t"+panel.source.metadata().variantCount()+"\t"+panel.bgen.sha256()
                        +"\t"+panel.mfi.sha256()+"\t"+shared+"\n");
            }
        }
    }

    private static void analyze(Map<String,String> opts, boolean mfi, Path dir,
                                Map<String,Object> meta, List<String> warnings) throws IOException {
        String profile=mfi?"r040-ukb":option(opts,"profile","r040-ukb","r038-topmed","r038-hrc","p250-ukb");
        boolean p250=profile.equals("p250-ukb");
        boolean uk=p250 || profile.equals("r040-ukb");
        if (p250 && opts.containsKey("maf-source")) throw new IOException("P250 has no MAF filter. Remove --maf-source");
        String mafSource=mfi?"panel":p250?"none":option(opts,"maf-source","panel","dosage");
        String idField=mfi?"snpid":option(opts,"id-field","snpid","rsid");
        boolean rs=idField.equals("rsid");
        if (uk && opts.containsKey("hard-gap")) throw new IOException(profile+" does not filter imputed hard calls. Remove --hard-gap");
        double gap=uk?0:number(FollowupSupport.required(opts,"hard-gap"),"hard-gap");
        if (gap<0 || gap>=0.5) throw new IOException("--hard-gap must be in [0,0.5)");
        var rule=new Rule(uk,rs,mafSource,gap);
        var file=input(opts,"input");
        meta.put("input_sha256",file.sha256());
        meta.put("profile",profile);
        var panels=new ArrayList<Panel>();
        var c=new Cohort();
        Pin sample=null, omit=null;
        if (mfi) {
            panels.add(new Panel(chromosome(FollowupSupport.required(opts,"chrom")),file,null,null));
            warnings.add("MFI-only screen. Confirm chromosome, panel and target population before applying this selection. No participant exclusions were evaluated.");
        } else {
            if (opts.containsKey("sample")) {
                sample=input(opts,"sample"); c.readSample(sample); meta.put("sample_sha256",sample.sha256());
            }
            List<String> external=c.ids;
            Path parent=file.path().getParent();
            Set<Path> paths=new HashSet<>();
            try (var table=open(file.path(),"chrom","bgen","mfi")) {
                for (var row:table) {
                    int chromosome=chromosome(field(row,"chrom"));
                    Pin b=Pin.read(parent.resolve(field(row,"bgen")).normalize());
                    Pin q=Pin.read(parent.resolve(field(row,"mfi")).normalize());
                    if (!paths.add(b.path()) || !paths.add(q.path())) throw new IOException("Duplicate input shard");
                    var source=rs ? BgenVariantSource.byRsid(b.path(),external) : new BgenVariantSource(b.path(),external);
                    var names=source.metadata().sampleIds();
                    if (c.ids==null) c.set(names,names);
                    if (!c.matches(names,sample!=null)) throw new IOException("BGEN sample identities or order differ between inputs");
                    if (source.metadata().variantCount()==0) throw new IOException("Empty BGEN shard");
                    c.variants=Math.addExact(c.variants,source.metadata().variantCount());
                    panels.add(new Panel(chromosome,q,b,source));
                    meta.put("bgen_"+panels.size()+"_sha256",b.sha256());
                    meta.put("mfi_"+panels.size()+"_sha256",q.sha256());
                }
            }
            if (panels.isEmpty()) throw new IOException("The panel manifest needs at least one data row");
            if (opts.containsKey("omit")) {
                omit=input(opts,"omit"); c.omit(omit); meta.put("omit_sha256",omit.sha256());
            }
            if (!uk) {
                for (Panel panel:panels) countMissing(panel,c,gap);
                warnings.add("R038 sample missingness uses all supplied variants before variant filtering. Confirm panel coverage, hard-call gap and upstream exclusions.");
                meta.put("hard_gap",gap);
            } else warnings.add("Apply participant QC separately or supply --omit for flagged individuals. No sex, aneuploidy or heterozygosity status is inferred.");
            c.finish(dir,uk);
            meta.put("samples_kept",c.kept);
            meta.put("samples_total",c.ids.size());
            if (p250) warnings.add("P250. This screen uses external INFO >0.7. For association use bt-java "
                    +"--min-mac 400 --correction firth-approx with your study-specific --p-threshold. "
                    +"Verify the analysis population and distinguish panel INFO from association-sample INFO.");
            warnings.add("Apply both keep.tsv and extract.txt to the original panel. Check identifier field and family IDs before running association tests.");
        }
        var results=new Results();
        results.screen(panels,dir,c,rule);
        if (results.tested==0) throw new IOException("No MFI rows");
        if (!mfi) {
            bridge(dir,panels,profile,idField,mafSource,sample);
            if (sample!=null) sample.check();
            if (omit!=null) omit.check();
            for (Panel panel:panels) {
                panel.bgen.check();
                panel.mfi.check();
            }
        }
        file.check();
        if (results.unknown>0) warnings.add(results.unknown+" variants lacked "+(p250?"INFO":"INFO or the selected MAF")
                +". Inspect variants.tsv before interpreting exclusions.");
        if (results.kept==0) warnings.add("No variants passed. Check the supplied statistics and study profile. Do not run downstream analyses on the empty selection.");
        meta.put("id_field",idField);
        meta.put("maf_source",mafSource);
        meta.put("variants_evaluated",results.tested);
        meta.put("variants_kept",results.kept);
    }
}
