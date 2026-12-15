/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Apply cohort-specific site criteria to a completed Michigan/Minimac result. */
final class MichiganImputationNative {
    static final Set<String> OPTIONS = Set.of("input","out","cohort","missingness");
    static final String HELP = """
            michigan-imputation result-qc --input RESULT[.gz] --cohort spark|spark-script|alspac|mcs|ibdverse --out NEW
              Read a Michigan/Minimac .info table or biallelic VCF with INFO/MAF (or AF) and INFO/R2.
              spark: MAF > .001 and R2 > .6. spark-script: .005 < ALT_Frq < .995 and R2 > .6.
              alspac: MAF >= .01. mcs: MAF >= .01, R2 >= .8 and missing GT <= 3%. ibdverse: R2 >= .3.
              Optional --missingness TSV[.gz] gives variant,ref,alt,missing_calls,total_calls for MCS.
              The variant key is the literal SNP field for .info or CHROM:POS for VCF. Use one assembly and cohort.
              Writes sites.tsv and summary.tsv, plus passing source rows in retained.vcf or retained.info.tsv.
            """;
    private static final List<String> VCF = List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO");
    private static final List<String> INFO = List.of("SNP","REF(0)","ALT(1)","ALT_Frq","MAF","Rsq","Genotyped");
    private static final List<String> COHORTS = List.of("spark","spark-script","alspac","mcs","ibdverse");
    private MichiganImputationNative() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("Michigan-imputation","result-qc",options,out,err,
                    (dir,manifest,warnings) -> evaluate(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See michigan-imputation result-qc --help.");
            return 2;
        }
    }

    record Key(String variant, String ref, String alt) {
        boolean supported() {
            return !ref.equalsIgnoreCase(alt) && dna(ref) && dna(alt);
        }
        private static boolean dna(String allele) {
            if (allele.isEmpty()) return false;
            for (int i=0;i<allele.length();i++) if ("ACGTacgt".indexOf(allele.charAt(i))<0) return false;
            return true;
        }
    }
    record Calls(long missing, long total) { }
    record Site(Key key, String origin, BigDecimal af, BigDecimal maf, String mafSource,
                        BigDecimal r2, Calls calls) { }
    enum Rule { PASS, FAIL, UNASSESSED, UNUSED, UNSUPPORTED }
    private record Decisions(Rule frequency, Rule quality, Rule missing, Rule result) { }

    static Rule minimum(BigDecimal value, String limit, boolean inclusive) {
        if (value==null) return Rule.UNASSESSED;
        int cmp=value.compareTo(new BigDecimal(limit));
        return cmp>0 || inclusive && cmp==0 ? Rule.PASS : Rule.FAIL;
    }

    private static Decisions decide(String cohort, Site site, Calls calls) {
        if (!site.key.supported()) return new Decisions(Rule.UNUSED,Rule.UNUSED,Rule.UNUSED,Rule.UNSUPPORTED);
        Rule frequency = switch (cohort) {
            case "spark" -> minimum(site.maf,"0.001",false);
            case "spark-script" -> minimum(minor(site.af),"0.005",false);
            case "alspac","mcs" -> minimum(site.maf,"0.01",true);
            default -> Rule.UNUSED;
        };
        Rule quality = switch (cohort) {
            case "spark","spark-script" -> minimum(site.r2,"0.6",false);
            case "mcs" -> minimum(site.r2,"0.8",true);
            case "ibdverse" -> minimum(site.r2,"0.3",true);
            default -> Rule.UNUSED;
        };
        Rule missing=Rule.UNUSED;
        if ("mcs".equals(cohort)) {
            if (calls==null || calls.total==0) missing=Rule.UNASSESSED;
            else {
                var allowed = BigDecimal.valueOf(calls.total).multiply(new BigDecimal(".03"));
                missing = BigDecimal.valueOf(calls.missing).compareTo(allowed)<=0 ? Rule.PASS : Rule.FAIL;
            }
        }
        var active=List.of(frequency,quality,missing);
        Rule result=active.contains(Rule.FAIL) ? Rule.FAIL : active.contains(Rule.UNASSESSED) ? Rule.UNASSESSED : Rule.PASS;
        return new Decisions(frequency,quality,missing,result);
    }

    static BigDecimal minor(BigDecimal af) {
        return af==null ? null : af.min(BigDecimal.ONE.subtract(af));
    }

    private static void evaluate(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        String cohort=FollowupSupport.required(opts,"cohort");
        if (!COHORTS.contains(cohort)) throw new IOException("Unknown cohort. Choose " + String.join(", ",COHORTS));
        Path input=Path.of(FollowupSupport.required(opts,"input"));
        Map<Key,Calls> side = Map.of();
        if (opts.containsKey("missingness")) {
            if (!cohort.equals("mcs")) throw new IOException("--missingness applies to mcs");
            Path file=Path.of(opts.get("missingness"));
            side=readMissingness(file);
            manifest.put("missingness_sha256",FollowupSupport.hash(file));
        }
        var used = new HashSet<Key>();
        var counts = new TreeMap<String,long[]>();
        var overall = new long[Rule.values().length];
        try (var reader=IntogenTables.reader(input)) {
            String first=reader.readLine();
            if (first==null) throw new IOException("Missing input header");
            boolean vcf=first.startsWith("##fileformat=VCFv4.");
            try (var retained=Files.newBufferedWriter(dir.resolve(vcf ? "retained.vcf" : "retained.info.tsv"));
                 var sites=VariantScoreAnalysis.output(dir,"sites.tsv","input_row","variant","ref","alt","origin",
                        "alt_af","maf","maf_source","r2","missing_calls","total_calls","frequency_rule","quality_rule",
                        "missingness_rule","decision")) {
                String header=first;
                while (vcf && header!=null && header.startsWith("##")) {
                    retained.write(header); retained.newLine(); header=reader.readLine();
                }
                if (header==null) throw new IOException("Missing #CHROM header");
                String[] names=header.split("\t",-1);
                var columns=headerColumns(names,vcf);
                retained.write(header); retained.newLine();
                long row=0;
                for (String line;(line=reader.readLine())!=null;) {
                    row++;
                    String[] fields=line.split("\t",-1);
                    if (fields.length!=names.length) throw new IOException("Wrong column count at data row " + row);
                    Site site;
                    try {
                        site=vcf ? variant(fields) : legacy(fields,columns);
                    } catch (IOException ex) {
                        throw new IOException("Data row "+row+": "+ex.getMessage(),ex);
                    }
                    Calls calls=site.calls;
                    Calls supplied=side.get(site.key);
                    if (supplied!=null) {
                        used.add(site.key);
                        if (calls!=null && !calls.equals(supplied))
                            throw new IOException("Supplied missingness disagrees with VCF GT at " + site.key.variant);
                        calls=supplied;
                    }
                    Decisions d=decide(cohort,site,calls);
                    overall[d.result.ordinal()]++;
                    counts.computeIfAbsent(site.origin,x->new long[Rule.values().length])[d.result.ordinal()]++;
                    sites.printRecord(row,site.key.variant,site.key.ref,site.key.alt,site.origin,show(site.af),
                            show(site.maf),site.mafSource,show(site.r2),calls==null?"NA":calls.missing,
                            calls==null?"NA":calls.total,d.frequency,d.quality,d.missing,d.result);
                    if (d.result==Rule.PASS) { retained.write(line); retained.newLine(); }
                }
                manifest.put("records",row);
            }
            manifest.put("input_format",vcf ? "VCF" : "Minimac info");
        }
        if (used.size()!=side.size()) throw new IOException("Missingness file contains "+(side.size()-used.size())+" unmatched allele keys");
        try (var summary=VariantScoreAnalysis.output(dir,"summary.tsv","group","records","pass","fail","unassessed","unsupported")) {
            summary(summary,"ALL",overall);
            for (var entry:counts.entrySet()) summary(summary,entry.getKey(),entry.getValue());
        }
        manifest.put("cohort",cohort);
        manifest.put("input_sha256",FollowupSupport.hash(input));
        if (overall[Rule.UNASSESSED.ordinal()]!=0)
            warnings.add("Inspect UNASSESSED criteria in sites.tsv. Supply missing source frequencies, R2 or an observed GT missingness table as applicable.");
        if (overall[Rule.UNSUPPORTED.ordinal()]!=0)
            warnings.add("UNSUPPORTED marks multiallelic, identical or non-literal alleles. Resolve these records separately.");
    }

    private static void summary(VariantScoreAnalysis.TableWriter out,String group,long[] bins) throws IOException {
        out.printRecord(group,Arrays.stream(bins).sum(),bins[Rule.PASS.ordinal()],bins[Rule.FAIL.ordinal()],
                bins[Rule.UNASSESSED.ordinal()],bins[Rule.UNSUPPORTED.ordinal()]);
    }

    static Map<String,Integer> headerColumns(String[] names,boolean vcf) throws IOException {
        var byName=new HashMap<String,Integer>();
        if (vcf) {
            if (names.length<8 || !Arrays.asList(names).subList(0,8).equals(VCF)
                    || (names.length>8 && (names.length<10 || !names[8].equals("FORMAT"))))
                throw new IOException("Expected fixed VCF columns, optionally FORMAT and distinct sample IDs");
            var samples=new HashSet<String>();
            for (int i=9;i<names.length;i++) if (names[i].isBlank()||!samples.add(names[i]))
                throw new IOException("Empty or duplicated VCF sample ID");
        } else {
            for (int i=0;i<names.length;i++) if (names[i].isBlank() || byName.put(names[i],i)!=null)
                throw new IOException("Empty or duplicated INFO-table header");
            for (String column:INFO) if (!byName.containsKey(column)) throw new IOException("Missing INFO-table column "+column);
        }
        return byName;
    }

    static Site legacy(String[] f,Map<String,Integer> col) throws IOException {
        Key key=new Key(f[col.get("SNP")],f[col.get("REF(0)")],f[col.get("ALT(1)")]);
        if (key.variant.isBlank() || key.variant.equals(".")) throw new IOException("Empty variant ID in SNP");
        String origin=switch (f[col.get("Genotyped")]) {
            case "Imputed" -> "IMPUTED";
            case "Genotyped" -> "TYPED";
            case "Typed_Only" -> "TYPED_ONLY";
            default -> "UNKNOWN";
        };
        if (!key.supported()) return new Site(key,origin,null,null,"NA",null,null);
        return site(key,origin,decimal(f[col.get("ALT_Frq")],"ALT_Frq",BigDecimal.ONE,key),
                decimal(f[col.get("MAF")],"MAF",new BigDecimal("0.5"),key),
                decimal(f[col.get("Rsq")],"Rsq",BigDecimal.ONE,key),null);
    }
    static BigDecimal decimal(String s,String name,BigDecimal maximum,Key key) throws IOException {
        return s.isEmpty() || s.equals("-") || s.equals("NA") ? null : TopmedImputationAudit.number(s,maximum,name,key.variant);
    }
    static Object show(BigDecimal value) { return value==null ? "NA" : value.toString(); }
    private static Site site(Key key,String origin,BigDecimal af,BigDecimal maf,BigDecimal r2,Calls calls) {
        if (maf!=null) return new Site(key,origin,af,maf,"REPORTED",r2,calls);
        return new Site(key,origin,af,minor(af),af==null ? "NA" : "FROM_ALT_AF",r2,calls);
    }

    static Site variant(String[] f) throws IOException {
        Key key=new Key(f[0]+":"+f[1],f[3],f[4]);
        if (f[0].isBlank() || f[0].equals(".") || nonnegativeLong(f[1],"POS")<1) throw new IOException("Invalid VCF CHROM/POS");
        var fields=Arrays.asList(f[7].split(";",-1));
        String origin=fields.contains("TYPED_ONLY") ? "TYPED_ONLY" : fields.contains("TYPED") ? "TYPED" :
                fields.contains("IMPUTED") ? "IMPUTED" : "UNKNOWN";
        if (!key.supported()) return new Site(key,origin,null,null,"NA",null,null);
        var info=TopmedImputationAudit.info(f[7],key.variant);
        Calls calls=null;
        if (f.length>8 && TopmedImputationAudit.format(f[8],key.variant).get(0).equals("GT")) {
            long missing=0;
            for (int i=9;i<f.length;i++) {
                int sep=f[i].indexOf(':');
                String gt=sep<0 ? f[i] : f[i].substring(0,sep);
                if (gt.equals(".") || gt.equals("0") || gt.equals("1")) {
                    if (gt.equals(".")) missing++;
                } else if (TopmedImputationAudit.hardCall(gt,key.variant)<0) missing++;
            }
            calls=new Calls(missing,f.length-9);
        }
        return site(key,origin,info.get("AF"),info.get("MAF"),info.get("R2"),calls);
    }
    private static long nonnegativeLong(String text,String column) throws IOException {
        try {
            long value=Long.parseLong(text);
            if (value>=0) return value;
        } catch (NumberFormatException ex) { /* report the column below */ }
        throw new IOException("Expected a nonnegative integer in "+column);
    }
    private static Map<Key,Calls> readMissingness(Path file) throws IOException {
        var byKey=new HashMap<Key,Calls>();
        try (var reader=IntogenTables.reader(file)) {
            if (!"variant\tref\talt\tmissing_calls\ttotal_calls".equals(reader.readLine()))
                throw new IOException("Expected missingness header: variant, ref, alt, missing_calls, total_calls");
            long row=0;
            for (String line;(line=reader.readLine())!=null;) {
                row++;
                String[] f=line.split("\t",-1);
                if (f.length!=5 || f[0].isBlank() || f[1].isBlank() || f[2].isBlank())
                    throw new IOException("Invalid missingness key at data row "+row);
                var key=new Key(f[0],f[1],f[2]);
                var counts=new Calls(nonnegativeLong(f[3],"missing_calls"),nonnegativeLong(f[4],"total_calls"));
                if (counts.missing>counts.total || byKey.put(key,counts)!=null)
                    throw new IOException("Duplicate missingness key or missing_calls exceeds total_calls at "+key.variant);
            }
        }
        return byKey;
    }
}
