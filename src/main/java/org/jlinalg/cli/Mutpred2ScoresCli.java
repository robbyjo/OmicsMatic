/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Lookup of supplied human missense scores and Pejaver Table 2 computational evidence. */
final class Mutpred2ScoresCli {
    private Mutpred2ScoresCli() {}
    private static final String NA = "NA", SCORE = "MutPred2_score";
    private static final String CALIBRATION = "Pejaver 2022 Table 2, doi:10.1016/j.ajhg.2022.10.013";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                mutpred2-scores annotate --input requests.tsv --scores scores.tsv --build GRCh38|GRCh37 --out NEW
                mutpred2-scores evidence --input selected.tsv --out NEW
                Requests: id, chrom, pos (one-based), ref, alt and optional transcript, protein.
                Scores: build, chrom, pos, ref, alt, transcript, protein, MutPred2_score. One context per row.
                Selected: id and MutPred2_score. Use tab-separated files and raw precomputed human scores only.
                No prediction or clinical classification. SKIP3 restore inputs. FAIL2 check data and options.
                See docs/literature/mutpred2-scores.md.""");
            return 0;
        }
        try {
            boolean lookup = args[0].equals("annotate");
            if (!lookup && !args[0].equals("evidence")) throw new IOException("Choose annotate or evidence");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),lookup ?
                    Set.of("input","scores","build","out") : Set.of("input","out"));
            return execute("mutpred2-scores",args[0],opts,out,err,(dir,m,w) -> {
                Pin file = input(opts,"input");
                Results result = new Results();
                if (lookup) {
                    String build = FollowupSupport.required(opts,"build");
                    if (!Set.of("GRCh37","GRCh38").contains(build)) throw new IOException("Choose GRCh37 or GRCh38");
                    Pin source = input(opts,"scores");
                    annotate(file.path(),source.path(),build,dir,result);
                    source.check();
                    m.put("scores_sha256",source.sha256());
                    m.put("build",build);
                } else evidence(file.path(),dir,result);
                file.check();
                m.put("input_sha256",file.sha256());
                m.put("calibration",CALIBRATION);
                m.put("evaluated",result.evaluated);
                m.put("unresolved",result.unresolved);
                w.add("Computational evidence only. Confirm score provenance, transcript and allele before interpretation. Do not combine correlated predictors as independent evidence.");
                if (result.unresolved>0) w.add(result.unresolved + " rows have no usable score. Review status and correct missing, conflicting or unmatched records. No category was inferred.");
                if (result.duplicates>0) w.add(result.duplicates + " requests matched repeated identical scores. Review source duplication.");
                result.write(dir);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mutpred2-scores --help.");
            return 2;
        }
    }

    // Preserve exact decimal boundaries and distinguish missing from a measured zero.
    private static String score(CSVRecord row) throws IOException {
        String raw = field(row,SCORE);
        if (raw.equals(NA) || raw.equals(".")) return NA;
        try {
            if (raw.length() > 64) throw new NumberFormatException();
            BigDecimal value = new BigDecimal(raw);
            if (value.scale() < -128 || value.scale() > 128 || value.signum()<0 || value.compareTo(BigDecimal.ONE)>0)
                throw new NumberFormatException();
            return value.stripTrailingZeros().toPlainString();
        } catch (NumberFormatException ex) {
            throw new IOException("Use one raw MutPred2 score in [0,1] or NA at row " + row.getRecordNumber());
        }
    }

    static String category(String text) {
        if (text.equals(NA)) return NA;
        BigDecimal x = new BigDecimal(text).movePointRight(3);
        if (x.compareTo(BigDecimal.TEN)<=0) return "BP4_strong";
        if (x.compareTo(BigDecimal.valueOf(197))<=0) return "BP4_moderate";
        if (x.compareTo(BigDecimal.valueOf(391))<=0) return "BP4_supporting";
        if (x.compareTo(BigDecimal.valueOf(932))>=0) return "PP3_strong";
        if (x.compareTo(BigDecimal.valueOf(829))>=0) return "PP3_moderate";
        if (x.compareTo(BigDecimal.valueOf(737))>=0) return "PP3_supporting";
        return "indeterminate";
    }

    private static String color(String category) {
        if (category.equals(NA)) return NA;
        return category.startsWith("PP3") ? "red" : category.startsWith("BP4") ? "green" : "yellow";
    }

    private record Summary(String status, String category) {}
    private static final class Results {
        long evaluated, unresolved, duplicates;
        final Map<Summary,Long> counts = new LinkedHashMap<>();
        void add(String status, String category) {
            counts.merge(new Summary(status,category),1L,Long::sum);
            if (category.equals(NA)) unresolved++; else evaluated++;
        }
        void write(Path dir) throws IOException {
            if (counts.isEmpty()) throw new IOException("Supply at least one input row");
            try (var table = output(dir,"summary.tsv","status","category","p174_color","rows")) {
                for (var e : counts.entrySet())
                    table.printRecord(e.getKey().status,e.getKey().category,color(e.getKey().category),e.getValue());
            }
        }
    }

    private static String label(CSVRecord row, String key) throws IOException {
        String s = field(row,key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl) || s.contains(";") || s.contains(","))
            throw new IOException("Use one exact " + key + " at row " + row.getRecordNumber());
        return s.equals(".") ? NA : s;
    }
    private static String id(CSVRecord row, Set<String> ids) throws IOException {
        String value = label(row,"id");
        if (value.equals(NA) || !ids.add(value)) throw new IOException("Use unique nonmissing IDs at row " + row.getRecordNumber());
        return value;
    }

    private static void evidence(Path input, Path dir, Results result) throws IOException {
        Set<String> ids = new HashSet<>();
        try (var table = open(input,"id",SCORE);
             var writer = output(dir,"evidence.tsv","id",SCORE,"status","category","p174_color")) {
            for (var r : table) {
                String value = score(r), cat = category(value);
                String status = value.equals(NA) ? "missing_score" : "ok";
                writer.printRecord(id(r,ids),value,status,cat,color(cat));
                result.add(status,cat);
            }
        }
    }

    private record Locus(String chromosome, int pos) {}
    private record Allele(Locus locus, String ref, String alt) {}
    private record Context(String transcript, String protein) {}
    private record Query(String id, Allele allele, Context selector) {}
    private record Source(Allele allele, Context context, String score) {}

    private static Allele allele(CSVRecord row, String build) throws IOException {
        if (row.isMapped("build") && !field(row,"build").equals(build))
            throw new IOException("Coordinate build differs from --build at row " + row.getRecordNumber());
        String chrom = field(row,"chrom");
        if (chrom.startsWith("chr")) chrom = chrom.substring(3);
        if (!chrom.matches("[1-9]|1[0-9]|2[0-2]|X|Y|MT")) throw new IOException("Check human chromosome at row " + row.getRecordNumber());
        String ref = field(row,"ref"), alt = field(row,"alt");
        if (ref.equals(alt) || !ref.matches("[ACGT]") || !alt.matches("[ACGT]"))
            throw new IOException("Expected distinct uppercase single-base genomic alleles at row " + row.getRecordNumber());
        return new Allele(new Locus(chrom,positive(field(row,"pos"),"pos")),ref,alt);
    }

    private static Context context(CSVRecord row) throws IOException {
        return new Context(row.isMapped("transcript") ? label(row,"transcript") : NA,
                           row.isMapped("protein") ? label(row,"protein") : NA);
    }

    private static void annotate(Path file, Path scores, String build, Path dir, Results result) throws IOException {
        var ids = new HashSet<String>();
        var queries = new ArrayList<Query>();
        var index = new HashMap<Locus,List<Source>>();
        try (var input = open(file,"id","chrom","pos","ref","alt")) {
            for (var row : input) {
                Query q = new Query(id(row,ids),allele(row,build),context(row));
                queries.add(q);
                index.computeIfAbsent(q.allele.locus,k -> new ArrayList<>());
            }
        }
        if (queries.isEmpty()) throw new IOException("No queries supplied");
        try (var table = open(scores,"build","chrom","pos","ref","alt","transcript","protein",SCORE)) {
            long rows = 0;
            for (var row : table) {
                rows++;
                var key = allele(row,build);
                var source = new Source(key,context(row),score(row));
                var matches = index.get(key.locus);
                if (matches != null) matches.add(source);
            }
            if (rows==0) throw new IOException("No score rows supplied");
        }
        try (var writer = output(dir,"annotations.tsv","id","build","chrom","pos","ref","alt",
                "requested_transcript","requested_protein","transcript","protein","matches",SCORE,"status","category","p174_color")) {
            for (var query : queries) {
                Allele a = query.allele;
                Context select = query.selector;
                var found = index.get(a.locus);
                boolean ref=false, alt=false, transcript=false;
                Set<Context> contexts = new HashSet<>();
                Set<String> values = new HashSet<>();
                int hits = 0;
                for (var row : found) {
                    if (!row.allele.ref.equals(a.ref)) continue;
                    ref = true;
                    if (!row.allele.alt.equals(a.alt)) continue;
                    alt = true;
                    if (!select.transcript.equals(NA) && !row.context.transcript.equals(select.transcript)) continue;
                    transcript = true;
                    if (!select.protein.equals(NA) && !row.context.protein.equals(select.protein)) continue;
                    hits++;
                    contexts.add(row.context);
                    values.add(row.score);
                }
                String status;
                if (found.isEmpty()) status = "not_found";
                else if (!ref) status = "reference_mismatch";
                else if (!alt) status = "alternate_mismatch";
                else if (!transcript) status = "transcript_mismatch";
                else if (hits==0) status = "protein_mismatch";
                else if (contexts.size()>1) status = "ambiguous_context";
                else if (values.size()>1) status = "conflicting_scores";
                else if (values.contains(NA)) status = "missing_score";
                else status = "ok";
                Context chosen = contexts.size()==1 ? contexts.iterator().next() : new Context(NA,NA);
                String value = status.equals("ok") ? values.iterator().next() : NA;
                if (hits>1 && status.equals("ok")) result.duplicates++;
                String cat = category(value);
                writer.printRecord(query.id,build,a.locus.chromosome,a.locus.pos,a.ref,a.alt,select.transcript,
                        select.protein,chosen.transcript,chosen.protein,hits,value,status,cat,color(cat));
                result.add(status,cat);
            }
        }
    }
}
