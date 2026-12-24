/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.MichiganImputationNative.*;

/** Streaming allele-key intersection of R022 array and whole-genome QC results. */
final class MinimacCohortIntersection {
    static final String HELP = """
            minimac-tools intersect-cohorts --cohorts COHORTS.tsv --out NEW [--summary-only true]
              TSV columns cohort, role (array or wgs), build, vcf. Supply coordinate-sorted VCFs
              on one declared build, including the QC-annotated WGS VCF. Each SNP must be present
              with MAF > .01 in every input, array R2 > .8 and WGS FILTER=PASS. WGS supports
              AF/MAF or observed allele counts (INFO/AC and AN, or GT) for the frequency criterion.
              Coordinates and ordered REF/ALT must match. Chromosome labels may have the chr prefix.
              Outputs are joint-sites.tsv, retained.tsv, cohort-summary.tsv and summary.tsv.
            """;
    private MinimacCohortIntersection() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opt=FollowupSupport.options(args, Set.of("cohorts","out","summary-only"));
            return VariantScoreAnalysis.execute("Minimac", "intersect-cohorts", opt,out,err,
                    (dir,manifest,warnings)->evaluate(opt,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See minimac-tools intersect-cohorts --help.");
            return 2;
        }
    }
    private record Position(String chrom, long pos) implements Comparable<Position> {
        private static final List<String> STANDARD=List.of("1","2","3","4","5","6","7","8","9","10","11",
                "12","13","14","15","16","17","18","19","20","21","22","X","Y","MT");
        private static int rank(String c) { int i=STANDARD.indexOf(c); return i<0 ? STANDARD.size() : i; }
        public int compareTo(Position b) {
            int c=Integer.compare(rank(chrom),rank(b.chrom));
            if (c==0) c=chrom.compareTo(b.chrom);
            return c==0 ? Long.compare(pos,b.pos) : c;
        }
    }
    private record Alleles(String ref,String alt) implements Comparable<Alleles> {
        public int compareTo(Alleles b) {
            int cmp=ref.compareTo(b.ref);
            return cmp==0 ? alt.compareTo(b.alt) : cmp;
        }
    }
    private record Row(Position position, Alleles alleles, Rule rule) {}

    private static Rule countFrequency(long ac,long an) throws IOException {
        if (ac<0 || an<0 || ac>an) throw new IOException("Inconsistent WGS AC/AN counts");
        if (an==0) return Rule.UNASSESSED;
        return BigDecimal.valueOf(Math.min(ac,an-ac)).movePointRight(2).compareTo(BigDecimal.valueOf(an))>0
                ? Rule.PASS : Rule.FAIL;
    }
    private static Long alleleCount(String item, String locus) throws IOException {
        String tag = item.substring(0,2);
        if (item.length() <= 3)
            throw new IOException("Missing WGS " + tag + " value at " + locus + ". Use . for an unknown count.");
        String value = item.substring(3);
        if (value.equals(".")) return null;
        try {
            long count = Long.parseLong(value);
            if (count >= 0) return count;
        } catch (NumberFormatException ignored) {
            // Use the same diagnostic for invalid and negative integers.
        }
        throw new IOException("Invalid WGS " + tag + " at " + locus + ". Supply a nonnegative integer.");
    }

    private static Rule sequenceFrequency(Site site,String[] f) throws IOException {
        String locus = f[0] + ":" + f[1];
        Long ac = null, an = null;
        boolean seenAc = false, seenAn = false;
        for (String item : f[7].split(";")) {
            if (item.equals("AC") || item.startsWith("AC=")) {
                if (seenAc) throw new IOException("Duplicate WGS AC at " + locus);
                seenAc = true;
                ac = alleleCount(item, locus);
            } else if (item.equals("AN") || item.startsWith("AN=")) {
                if (seenAn) throw new IOException("Duplicate WGS AN at " + locus);
                seenAn = true;
                an = alleleCount(item, locus);
            }
        }
        if (ac != null && an != null && ac > an)
            throw new IOException("WGS AC exceeds AN at " + locus);
        if (site.maf()!=null) return MinimacStudyQc.arrayFrequency(site);
        if (ac != null && an != null) return countFrequency(ac,an);
        if (f.length<10) return Rule.UNASSESSED;
        int gt=Arrays.asList(f[8].split(":",-1)).indexOf("GT");
        if (gt<0) return Rule.UNASSESSED;
        long alt=0,called=0;
        for (int i=9;i<f.length;i++) {
            String[] values=f[i].split(":",-1);
            if (gt>=values.length) continue;
            for (String allele:values[gt].split("[|/]",-1)) {
                if (allele.equals(".")) continue;
                if (!allele.equals("0") && !allele.equals("1")) throw new IOException("Invalid biallelic GT at "+site.key().variant());
                called++;
                if (allele.equals("1")) alt++;
            }
        }
        return countFrequency(alt,called);
    }

    private static final class Input implements Closeable {
        final String name,role;
        final Impute5Original.Pin pin;
        final BufferedReader reader;
        final long[] counts=new long[Rule.values().length];
        int columns;
        Row next;
        Position previous;
        long records,absent;

        Input(String name,String role,Impute5Original.Pin pin) throws IOException {
            this.name=name;this.role=role;this.pin=pin;
            reader=IntogenTables.reader(pin.path());
            try {
                String header=reader.readLine();
                if (header==null || !header.startsWith("##fileformat=VCFv4.")) throw new IOException("Expected VCF input for "+name);
                while (header!=null && header.startsWith("##")) header=reader.readLine();
                if (header==null) throw new IOException("Missing VCF column header in "+name);
                var fields=header.split("\t",-1);
                headerColumns(fields,true);columns=fields.length;advance();
            } catch (IOException | RuntimeException e) { reader.close();throw e; }
        }
        public void close() throws IOException { reader.close(); }
        void advance() throws IOException {
            String line=reader.readLine();
            if (line==null) { next=null;return; }
            String[] f=line.split("\t",-1);
            if (f.length!=columns) throw new IOException("VCF field count changed in "+name);
            Site s=variant(f);
            var p=new Position(MinimacStudyQc.contig(f[0]),Long.parseLong(f[1]));
            if (previous!=null && previous.compareTo(p)>0)
                throw new IOException("Out-of-order position in "+name+" at "+f[0]+":"+f[1]);
            previous=p;
            var alleles=new Alleles(s.key().ref().toUpperCase(Locale.ROOT),s.key().alt().toUpperCase(Locale.ROOT));
            Rule rule;
            if (!s.key().supported() || alleles.ref.length()!=1 || alleles.alt.length()!=1) rule=Rule.UNSUPPORTED;
            else if (role.equals("array")) rule=MinimacStudyQc.result(MinimacStudyQc.arrayFrequency(s),MinimacStudyQc.arrayQuality(s));
            else {
                Rule filter=switch(f[6]) { case "PASS" -> Rule.PASS; case "." -> Rule.UNASSESSED; default -> Rule.FAIL; };
                rule=MinimacStudyQc.result(filter,sequenceFrequency(s,f));
            }
            next=new Row(p,alleles,rule);records++;counts[rule.ordinal()]++;
        }
    }

    private static void evaluate(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var roster=PhmTables.input(opts,"cohorts");
        var inputs=new ArrayList<Input>();
        var names=new HashSet<String>();
        var paths=new HashSet<Path>();
        var hashes=new LinkedHashMap<String,String>();
        String build=null;
        try {
            try(var table=PhmTables.open(roster.path(),"cohort","role","build","vcf")) {
                for(var row:table) {
                    String name=PhmTables.field(row,"cohort"),role=PhmTables.field(row,"role"),assembly=PhmTables.field(row,"build");
                    Path path=roster.path().getParent().resolve(PhmTables.field(row,"vcf")).normalize();
                    if (!names.add(name) || !paths.add(path)) throw new IOException("Duplicate cohort or VCF in the roster");
                    if (!Set.of("array","wgs").contains(role)) throw new IOException("Invalid role for "+name);
                    if (build!=null && !assembly.equals(build)) throw new IOException("Mixed genome builds in cohort roster");
                    build=assembly;
                    var pin=PhmTables.input(Map.of("vcf",path.toString()),"vcf");
                    for (Input prior : inputs) {
                        if (java.nio.file.Files.isSameFile(prior.pin.path(),pin.path()))
                            throw new IOException("Cohorts " + prior.name + " and " + name
                                    + " use the same VCF. Supply a separate source file for each cohort.");
                    }
                    hashes.put(name,pin.sha256());
                    inputs.add(new Input(name,role,pin));
                }
            }
            if (inputs.stream().noneMatch(i->i.role.equals("array")) || inputs.stream().noneMatch(i->i.role.equals("wgs")))
                throw new IOException("The R022 intersection needs both array and WGS cohorts");
            intersect(inputs,dir,MinimacStudyQc.summaryOnly(opts),warnings);
            for (var i:inputs) i.pin.check();
            roster.check();manifest.put("genome_build",build);manifest.put("cohort_source_sha256",hashes);
            manifest.put("roster_sha256",roster.sha256());
        } finally {
            IOException failure=null;
            for (var i:inputs) try { i.close(); } catch (IOException e) { if (failure==null) failure=e; else failure.addSuppressed(e); }
            if (failure!=null) throw failure;
        }
    }

    private static void intersect(List<Input> inputs,Path dir,boolean summaryOnly,List<String> warnings) throws IOException {
        Map<String,Long> totals=new LinkedHashMap<>();
        for (String k:List.of("PASS","FAIL","MISSING_COHORT","UNASSESSED","UNSUPPORTED")) totals.put(k,0L);
        var columns=new ArrayList<>(List.of("chrom","pos","ref","alt","decision"));
        for (var i:inputs) columns.add("cohort_"+i.name);
        try (var ledger=summaryOnly ? null : VariantScoreAnalysis.output(dir,"joint-sites.tsv",columns.toArray(String[]::new));
             var retained=summaryOnly ? null : VariantScoreAnalysis.output(dir,"retained.tsv","chrom","pos","ref","alt")) {
            for (;;) {
                Position pos=null;
                for (var i:inputs) if (i.next!=null && (pos==null || i.next.position.compareTo(pos)<0)) pos=i.next.position;
                if (pos==null) break;
                var atPosition=new TreeMap<Alleles,Rule[]>();
                for (int j=0;j<inputs.size();j++) {
                    Input i=inputs.get(j);
                    while (i.next!=null && i.next.position.equals(pos)) {
                        var per=atPosition.computeIfAbsent(i.next.alleles,k->new Rule[inputs.size()]);
                        if (per[j]!=null) throw new IOException("Duplicate allele key in "+i.name+" at "+pos.chrom+":"+pos.pos);
                        per[j]=i.next.rule;i.advance();
                    }
                }
                for (var entry:atPosition.entrySet()) {
                    Rule[] per=entry.getValue();
                    boolean missing=false;
                    for (int j=0;j<per.length;j++) if (per[j]==null) { inputs.get(j).absent++;missing=true; }
                    String decision=missing ? "MISSING_COHORT" : MinimacStudyQc.result(per).name();
                    totals.merge(decision,1L,Long::sum);
                    Alleles pair=entry.getKey();
                    if (ledger!=null) {
                        var fields=new ArrayList<Object>(List.of(pos.chrom,pos.pos,pair.ref,pair.alt,decision));
                        for(Rule r:per) fields.add(r==null ? "ABSENT" : r.name());
                        ledger.printRecord(fields.toArray());
                    }
                    if (retained!=null && decision.equals("PASS")) retained.printRecord(pos.chrom,pos.pos,pair.ref,pair.alt);
                }
            }
        }
        try (var out=VariantScoreAnalysis.output(dir,"summary.tsv","decision","allele_keys")) {
            for (var r:totals.entrySet()) out.printRecord(r.getKey(),r.getValue());
        }
        try (var out=VariantScoreAnalysis.output(dir,"cohort-summary.tsv","cohort","role","records","pass","fail","unassessed","unsupported","absent")) {
            for(var i:inputs) out.printRecord(i.name,i.role,i.records,i.counts[Rule.PASS.ordinal()],i.counts[Rule.FAIL.ordinal()],
                    i.counts[Rule.UNASSESSED.ordinal()],i.counts[Rule.UNSUPPORTED.ordinal()],i.absent);
        }
        if (totals.get("UNASSESSED")>0) warnings.add("Some common SNPs lacked a frequency, imputation quality or explicit WGS FILTER. Inspect the cohort reports and the original site fields.");
        if (totals.get("PASS")==0) warnings.add("No allele key met every cohort criterion. Check genome builds, ordered REF/ALT, input coverage, site frequencies and QC annotations.");
    }
}
