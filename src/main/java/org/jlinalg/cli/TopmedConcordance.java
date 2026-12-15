/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Streams imputed and observed VCFs grouped at the same autosomal position. */
final class TopmedConcordance {
    static final Set<String> OPTIONS = Set.of("vcf","truth","out");
    private static final long END = Long.MAX_VALUE;
    private static final String NA = "NA";

    private TopmedConcordance() { }

    private record Key(String contig, String ref, String alt) { }
    private record Shared(int prediction, int truth) { }

    private static final class Cursor {
        private final BufferedReader reader;
        private final String role;
        private final VariantScoreAnalysis.TableWriter unmatched;
        private final String[] samples;
        private long coordinate, row, excluded;
        private String[] next;

        Cursor(BufferedReader reader, String role, VariantScoreAnalysis.TableWriter unmatched) throws IOException {
            this.reader=reader;
            this.role=role;
            this.unmatched=unmatched;
            samples=TopmedImputationAudit.header(reader);
            advance();
        }

        private void advance() throws IOException {
            for (String line; (line=reader.readLine())!=null;) {
                row++;
                String[] fields=line.split("\t",-1);
                if (fields.length!=9+samples.length)
                    throw new IOException(role+" VCF record "+row+" has the wrong number of columns");
                int pos;
                try {
                    pos=Integer.parseInt(fields[1]);
                    if (pos<1 || fields[0].isEmpty()) throw new NumberFormatException();
                } catch (NumberFormatException e) {
                    throw new IOException(role+" has an invalid coordinate at record "+row);
                }
                String reason=TopmedImputationAudit.exclusion(fields);
                if (reason!=null) {
                    reject(fields,reason);
                    continue;
                }
                int chrom=Integer.parseInt(fields[0].startsWith("chr") ? fields[0].substring(3) : fields[0]);
                long point=((long)chrom<<32)+pos;
                if (point<coordinate)
                    throw new IOException("Sort "+role+" VCF in numeric autosome/position order before record "+row);
                coordinate=point;
                next=fields;
                return;
            }
            next=null;
            coordinate=END;
        }

        Map<Key,List<String[]>> take(long point) throws IOException {
            Map<Key,List<String[]>> group=new LinkedHashMap<>();
            while (coordinate==point && next!=null) {
                var key=new Key(next[0],next[3],next[4]);
                group.computeIfAbsent(key,k->new ArrayList<>()).add(next);
                advance();
            }
            return group;
        }

        void reject(String[] fields,String reason) throws IOException {
            unmatched.printRecord(role,fields[0],fields[1],fields[2],fields[3],fields[4],reason);
            excluded++;
        }
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path prediction=input(options,"vcf"), truth=input(options,"truth");
        if (Files.isSameFile(prediction,truth))
            throw new IOException("Supply a distinct observed genotype truth VCF for concordance");
        String predictionHash=FollowupSupport.hash(prediction), truthHash=FollowupSupport.hash(truth);
        manifest.put("vcf_sha256",predictionHash);
        manifest.put("truth_sha256",truthHash);
        long sites=0, pairs=0, defined=0;
        try (var pr=IntogenTables.reader(prediction); var tr=IntogenTables.reader(truth);
             var unmatched=VariantScoreAnalysis.output(out,"unmatched.tsv","source","chrom","pos","id","ref","alt","reason");
             var sampleTable=VariantScoreAnalysis.output(out,"samples.tsv","sample","membership");
             var result=VariantScoreAnalysis.output(out,"variants.tsv","chrom","pos","id","ref","alt","origin",
                 "reported_r2","shared_samples","paired","missing_ds","missing_truth_gt","both_missing",
                 "truth_alt_af","dosage_alt_af","empirical_r2","rmse","format_ds","format_truth_gt")) {
            var pred=new Cursor(pr,"IMPUTED",unmatched);
            var obs=new Cursor(tr,"TRUTH",unmatched);
            List<Shared> samples=sharedSamples(pred.samples,obs.samples,sampleTable);
            if (samples.isEmpty()) throw new IOException("Prediction and truth VCFs have no matching sample IDs");
            manifest.put("shared_samples",samples.size());
            while (pred.coordinate!=END || obs.coordinate!=END) {
                long point=Math.min(pred.coordinate,obs.coordinate);
                var p=pred.take(point);
                var t=obs.take(point);
                for (var entry:p.entrySet()) {
                    List<String[]> predictions=entry.getValue();
                    List<String[]> observed=t.get(entry.getKey());
                    if (observed==null) {
                        for (var r:predictions) pred.reject(r,t.isEmpty()?"ABSENT_FROM_TRUTH":"ALLELE_OR_CONTIG_MISMATCH");
                    } else if (predictions.size()!=1 || observed.size()!=1) {
                        for (var r:predictions) pred.reject(r,"AMBIGUOUS_DUPLICATE_KEY");
                        for (var r:observed) obs.reject(r,"AMBIGUOUS_DUPLICATE_KEY");
                    } else {
                        var r=predictions.get(0);
                        String locus=r[0]+":"+r[1];
                        var scored=measure(r,observed.get(0),samples,locus);
                        var info=TopmedImputationAudit.info(r[7],locus);
                        BigDecimal r2=info.get("R2");
                        result.printRecord(r[0],r[1],r[2],r[3],r[4],origin(r[7]),r2==null?NA:r2,
                            samples.size(),scored.paired,scored.missingDose,scored.missingGt,scored.bothMissing,
                            value(scored.paired==0?Double.NaN:scored.gtMean/2),
                            value(scored.paired==0?Double.NaN:scored.dsMean/2),
                            value(scored.rSquared()),value(scored.rmse()),scored.dsPresent,scored.gtPresent);
                        sites++;
                        pairs+=scored.paired;
                        if (Double.isFinite(scored.rSquared())) defined++;
                    }
                }
                for (var entry:t.entrySet()) if (!p.containsKey(entry.getKey()))
                    for (var r:entry.getValue()) obs.reject(r,p.isEmpty()?"ABSENT_FROM_IMPUTED":"ALLELE_OR_CONTIG_MISMATCH");
            }
            manifest.put("unmatched_or_excluded_prediction_records",pred.excluded);
            manifest.put("unmatched_or_excluded_truth_records",obs.excluded);
        }
        if (!predictionHash.equals(FollowupSupport.hash(prediction)) || !truthHash.equals(FollowupSupport.hash(truth)))
            throw new IOException("An input VCF changed during concordance");
        manifest.put("matched_variant_keys",sites);
        manifest.put("paired_dosage_truth_values",pairs);
        manifest.put("empirical_r2_defined",defined);
        warnings.add("Use independent observed truth on the same reference assembly. Sites require identical chromosome labels, positions, REF, ALT and shared sample IDs. Check unmatched.tsv and samples.tsv.");
        warnings.add("Empirical R-squared uses paired FORMAT/DS and observed diploid FORMAT/GT. Constant vectors and fewer than two pairs have undefined correlation; RMSE uses every available pair. INFO/R2 is the imputation model's reported quality.");
        if (sites==0 || pairs==0) warnings.add("No paired dosages and observed genotypes were available. Check input keys, FORMAT/DS, FORMAT/GT and sample membership.");
    }

    private static Path input(Map<String,String> options,String name) throws IOException {
        Path p=Path.of(FollowupSupport.required(options,name));
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Supply the "+name+" VCF: "+p);
        return p;
    }

    private static List<Shared> sharedSamples(String[] pred,String[] truth,VariantScoreAnalysis.TableWriter out)
            throws IOException {
        Map<String,Integer> ix=new HashMap<>();
        for (int i=0;i<truth.length;i++) ix.put(truth[i],i);
        List<Shared> pairs=new ArrayList<>();
        boolean[] paired=new boolean[truth.length];
        for (int i=0;i<pred.length;i++) {
            Integer j=ix.get(pred[i]);
            if (j!=null) { pairs.add(new Shared(i+9,j+9)); paired[j]=true; }
            out.printRecord(pred[i],j==null?"IMPUTED_ONLY":"SHARED");
        }
        for (int i=0;i<truth.length;i++) if (!paired[i]) out.printRecord(truth[i],"TRUTH_ONLY");
        return pairs;
    }

    private static String origin(String raw) throws IOException {
        List<String> flags=Arrays.asList(raw.split(";"));
        if (flags.contains("TYPED_ONLY") && flags.contains("IMPUTED"))
            throw new IOException("Conflicting INFO/TYPED_ONLY and INFO/IMPUTED flags");
        if (flags.contains("TYPED_ONLY")) return "TYPED_ONLY";
        if (flags.contains("TYPED")) return "TYPED";
        if (flags.contains("IMPUTED")) return "IMPUTED_ONLY";
        return "UNSPECIFIED";
    }

    private static final class Metrics {
        boolean dsPresent,gtPresent;
        int paired,missingDose,missingGt,bothMissing;
        double dsMean,gtMean,dsSS,gtSS,cross,sse;

        void add(BigDecimal dose,int gt) {
            if (dose==null) missingDose++;
            if (gt<0) missingGt++;
            if (dose==null && gt<0) bothMissing++;
            if (dose==null || gt<0) return;
            double ds=dose.doubleValue();
            paired++;
            double dd=ds-dsMean, dg=gt-gtMean;
            dsMean+=dd/paired;
            gtMean+=dg/paired;
            dsSS+=dd*(ds-dsMean);
            gtSS+=dg*(gt-gtMean);
            cross+=dd*(gt-gtMean);
            sse+=(ds-gt)*(ds-gt);
        }

        double rSquared() {
            if (paired<2 || dsSS<=0 || gtSS<=0) return Double.NaN;
            double r=cross/Math.sqrt(dsSS)/Math.sqrt(gtSS);
            return Math.min(1,r*r);
        }
        double rmse() { return paired==0?Double.NaN:Math.sqrt(sse/paired); }
    }

    private static Metrics measure(String[] pred,String[] truth,List<Shared> samples,String locus) throws IOException {
        var pf=TopmedImputationAudit.format(pred[8],locus);
        var tf=TopmedImputationAudit.format(truth[8],locus);
        int ds=pf.indexOf("DS"), gt=tf.indexOf("GT");
        var result=new Metrics();
        result.dsPresent=ds>=0;
        result.gtPresent=gt>=0;
        for (Shared s:samples) {
            String dose=TopmedImputationAudit.field(TopmedImputationAudit.values(pred[s.prediction],pf,locus),ds);
            String call=TopmedImputationAudit.field(TopmedImputationAudit.values(truth[s.truth],tf,locus),gt);
            result.add(TopmedImputationAudit.number(dose,BigDecimal.valueOf(2),"FORMAT/DS",locus),
                    TopmedImputationAudit.hardCall(call,locus));
        }
        return result;
    }

    private static Object value(double x) { return Double.isFinite(x)?x:NA; }
}
