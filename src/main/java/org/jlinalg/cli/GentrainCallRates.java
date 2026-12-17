/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.BitSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

final class GentrainCallRates {
    private GentrainCallRates() {}
    static final Set<String> OPTIONS=Set.of("calls","assay-markers","sample-roster","out","min-call-rate",
            "rule","coding","min-gc-score","marker-column","sample-column","genotype-column","gc-column");
    static final String HELP="""
            gentrain call-rates --calls CALLS --assay-markers ASSAY_IDS.txt --out NEW [--sample-roster IDS.txt]
              --rule called (default) uses AA/AB/BB assignments; --coding ahb accepts legacy A/H/B.
              --rule gencall --min-gc-score X counts calls strictly above an explicit per-genotype score cutoff.
              The denominator is the full supplied assay. Missing marker rows are counted and reported.
              The sample retention threshold --min-call-rate defaults to 0.95 and is inclusive.
            """;
    private static final class Sample {
        BitSet seen=new BitSet();
        int reported,called;
        void add(int index,boolean positive,int n,String id,String marker) throws IOException {
            if (seen==null || seen.get(index)) throw new IOException("Duplicate genotype pair "+id+" / "+marker);
            seen.set(index); reported++;
            if (positive) called++;
            if (reported==n) seen=null;
        }
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path assay=Path.of(FollowupSupport.required(opts,"assay-markers"));
        Path input=Path.of(FollowupSupport.required(opts,"calls"));
        Map<String,Integer> markers=ids(assay);
        Map<String,Sample> samples=new LinkedHashMap<>();
        boolean roster=opts.containsKey("sample-roster");
        if (roster) {
            Path file=Path.of(opts.get("sample-roster"));
            for (String id:ids(file).keySet()) samples.put(id,new Sample());
            manifest.put("sample_roster_sha256",FollowupSupport.hash(file));
        }
        String rule=opts.getOrDefault("rule","called"),coding=opts.getOrDefault("coding","ab");
        if (!Set.of("called","gencall").contains(rule) || !Set.of("ab","ahb").contains(coding))
            throw new IOException("Choose --rule called or gencall and --coding ab or ahb");
        boolean byScore=rule.equals("gencall");
        if (byScore && (opts.containsKey("coding") || opts.containsKey("genotype-column"))
                || !byScore && (opts.containsKey("gc-column") || opts.containsKey("min-gc-score")))
            throw new IOException("Use genotype/coding options with --rule called or score options with --rule gencall");
        BigDecimal minimum=GentrainQuality.number(opts.getOrDefault("min-call-rate","0.95"),false,"--min-call-rate");
        BigDecimal gc=byScore?GentrainQuality.number(FollowupSupport.required(opts,"min-gc-score"),false,"--min-gc-score"):null;
        long outsideAssay=0, outsideRoster=0;
        try (var reader=GwasE2gTsv.open(input)) {
            var schema=GenomeStudioInputs.header(reader,input);
            var names=schema.names();
            int marker=column(names,opts,"marker-column","marker","SNP Name");
            int sample=column(names,opts,"sample-column","sample","Sample ID","Sample Name");
            boolean alleles=!byScore && coding.equals("ab") && !opts.containsKey("genotype-column")
                    && (names.containsKey("Allele1 - AB") || names.containsKey("Allele1...AB"));
            int a1=alleles?GenomeStudioInputs.require(names,"Allele1 - AB"):-1;
            int a2=alleles?GenomeStudioInputs.require(names,"Allele2 - AB"):-1;
            int metric=-1;
            if (byScore) {
                String name=GentrainQuality.column(names,opts.get("gc-column"),List.of("GC Score","GenCall Score"),"gc-column");
                if (name.toLowerCase(Locale.ROOT).replaceAll("[^a-z]","").contains("gentrain"))
                    throw new IOException("Use a per-genotype GenCall score for --rule gencall");
                metric=names.get(name);
            } else if (!alleles) metric=column(names,opts,"genotype-column","genotype","GType");
            try (var parser=schema.format().parse(reader)) {
                for (var row:parser) {
                    if (row.size()!=names.size()) throw new IOException("Incorrect field count on call row "+row.getRecordNumber());
                    String sid=valid(row.get(sample)),mid=valid(row.get(marker));
                    if (roster && !samples.containsKey(sid)) {outsideRoster++; continue;}
                    Sample s=samples.computeIfAbsent(sid,k->new Sample());
                    Integer locus=markers.get(mid);
                    if (locus==null) {outsideAssay++; continue;}
                    String raw=alleles?row.get(a1).strip()+row.get(a2).strip():row.get(metric).strip();
                    boolean positive=byScore?passingScore(raw,gc):called(raw,coding);
                    s.add(locus,positive,markers.size(),sid,mid);
                }
            }
        }
        if (samples.isEmpty()) warnings.add("No samples were available. Check the call table or provide --sample-roster.");
        if (outsideAssay>0 || outsideRoster>0) warnings.add("Excluded "+outsideAssay+" rows outside the assay and "
                +outsideRoster+" rows outside the selected sample roster. Verify the assay and sample IDs.");
        int retained=0,incomplete=0;
        BigDecimal denominator=BigDecimal.valueOf(markers.size());
        BigDecimal cutoffCount=minimum.multiply(denominator);
        try (var out=VariantScoreAnalysis.output(dir,"sample-call-rates.tsv","sample","call_rate","called","assayed",
                    "reported","uncalled","unreported","status");
             var pass=Files.newBufferedWriter(dir.resolve("retained-samples.txt"));
             var fail=Files.newBufferedWriter(dir.resolve("excluded-samples.txt"))) {
            for (var row:samples.entrySet()) {
                var s=row.getValue();BigDecimal called=BigDecimal.valueOf(s.called);
                boolean keep=called.compareTo(cutoffCount)>=0;
                var ids=keep?pass:fail;ids.write(row.getKey());ids.newLine();
                out.printRecord(row.getKey(),called.divide(denominator,MathContext.DECIMAL128).stripTrailingZeros(),
                        s.called,markers.size(),s.reported,s.reported-s.called,markers.size()-s.reported,
                        keep?"retained":"below-threshold");
                if (s.reported<markers.size()) incomplete++;
                if (keep) retained++;
            }
        }
        if (incomplete>0) warnings.add(incomplete+" samples lack assay rows. Unreported markers remain in each assay denominator. See sample-call-rates.tsv.");
        if (!samples.isEmpty() && retained==0) warnings.add("No samples met the call-rate threshold. Check the denominator and call rule.");
        manifest.put("assay_markers",markers.size());manifest.put("sample_count",samples.size());manifest.put("retained",retained);
        manifest.put("min_call_rate",minimum.toString());manifest.put("rule",rule);
        if (byScore) manifest.put("strict_gencall_cutoff",gc.toString()); else manifest.put("genotype_coding",coding);
        manifest.put("rows_outside_assay",outsideAssay);manifest.put("rows_outside_roster",outsideRoster);
        manifest.put("assay_sha256",FollowupSupport.hash(assay));manifest.put("calls_sha256",FollowupSupport.hash(input));
    }
    private static int column(Map<String,Integer> names,Map<String,String> opts,String option,String... aliases) throws IOException {
        return names.get(GentrainQuality.column(names,opts.get(option),List.of(aliases),option));
    }
    private static String valid(String id) throws IOException {
        if (id.isBlank() || !id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl))
            throw new IOException("Empty, padded or control-character sample or marker ID");
        return id;
    }
    private static Map<String,Integer> ids(Path path) throws IOException {
        var result=new LinkedHashMap<String,Integer>();
        try (var reader=GwasE2gTsv.open(path)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (line.isBlank()) continue;
                String id=valid(line);
                if (result.putIfAbsent(id,result.size())!=null) throw new IOException("Repeated identifier "+id+" in "+path);
            }
        }
        if (result.isEmpty()) throw new IOException("Empty identifier list "+path);
        return result;
    }
    private static boolean passingScore(String raw,BigDecimal gc) throws IOException {
        if (Set.of("",".","NA","N/A","NAN","NULL").contains(raw.toUpperCase(Locale.ROOT))) return false;
        return GentrainQuality.number(raw,false,"per-genotype GenCall score").compareTo(gc)>0;
    }
    private static boolean called(String raw,String coding) throws IOException {
        String gt=raw.toUpperCase(Locale.ROOT);
        if (Set.of("",".","NA","N/A","NAN","NULL","NC","NO CALL","NOCALL","NO_CALL","--").contains(gt)) return false;
        if (coding.equals("ahb") && gt.equals("U")) return false;
        if ((coding.equals("ahb")?Set.of("A","H","B"):Set.of("AA","AB","BA","BB")).contains(gt)) return true;
        throw new IOException("Unrecognized genotype '"+raw+"' for --coding "+coding+". Declare the original A/B coding");
    }
}
