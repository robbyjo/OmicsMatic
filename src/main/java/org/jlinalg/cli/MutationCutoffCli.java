/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R030 human CADD PHRED 1.3 / HGMD 95% gene-specific Mutation Significance Cutoff. */
final class MutationCutoffCli {
    private MutationCutoffCli() {}
    private static final String HELP = """
            mutation-cutoff apply --variants SCORED.tsv --thresholds MSC.tsv --out NEW
              R030 only. Supply GRCh37 coding variants with CADD 1.3 PHRED scores
              and matching HGMD 95% Mutation Significance Cutoff thresholds.
              Variants require gene, chrom, pos (1-based), ref, alt, cadd_phred.
              Thresholds require gene and msc. See docs/literature/mutation-cutoff.md.
              Equality passes. Missing genes or scores remain unassessed.
              SKIP3. Restore missing inputs. FAIL2. Check formats, alleles and duplicates.
              For research use only. No clinical classification.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!"apply".equals(args[0])) throw new IllegalArgumentException("Choose apply");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("variants","thresholds","out"));
            return VariantScoreAnalysis.execute("mutation-cutoff","apply",opts,out,err,(dir,m,w) -> {
                Pin variants = input(opts,"variants"), thresholds = input(opts,"thresholds");
                m.put("variants_sha256",variants.sha256());
                m.put("thresholds_sha256",thresholds.sha256());
                m.put("profile","R030 GRCh37 CADD 1.3 PHRED HGMD MSC 95%");
                var cutoffs = thresholds(thresholds.path());
                m.put("thresholds",cutoffs.size());
                apply(variants.path(),cutoffs,dir,m,w);
                variants.check();
                thresholds.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See mutation-cutoff --help.");
            return 2;
        }
    }

    private record Threshold(BigDecimal score, String source) {}
    private record Variant(String chrom, int pos, String ref, String alt) {}
    private static final class Gene {
        final Set<Variant> variants = new HashSet<>();
        int assessed, passing;
    }

    private static final List<String> TABLE2 = List.of("Gene","N_mutations","Mean","Median",
            "95CI_lower","95CI_upper","Min","Max","MSC","Evidence");

    private static Map<String,Threshold> thresholds(Path path) throws IOException {
        Map<String,Threshold> result = new HashMap<>();
        try (var table = open(path)) {
            var header = table.getHeaderNames();
            boolean original = header.equals(TABLE2);
            if (!original && !header.containsAll(List.of("gene","msc")))
                throw new IOException("Supply gene and msc or export the unmodified Supp2 column layout as TSV");
            for (var row : table) {
                profile(row);
                String gene = gene(field(row,original ? "Gene" : "gene"));
                String source = original ? field(row,"Evidence") : row.isMapped("evidence") ? field(row,"evidence") : "unspecified";
                // For population-based extrapolations MSC may differ from 95CI_lower.
                var t = new Threshold(score(field(row,original ? "MSC" : "msc")),source);
                if (result.putIfAbsent(gene,t)!=null) throw new IOException("Duplicate threshold for " + gene);
            }
        }
        if (result.isEmpty()) throw new IOException("Provide at least one threshold");
        return result;
    }

    private static void profile(org.apache.commons.csv.CSVRecord row) throws IOException {
        if ((row.isMapped("assembly") && !Set.of("GRCh37","hg19").contains(field(row,"assembly")))
                || (row.isMapped("cadd_version") && !field(row,"cadd_version").equals("1.3"))
                || (row.isMapped("database") && !field(row,"database").equals("HGMD"))
                || (row.isMapped("ci") && !field(row,"ci").equals("95")))
            throw new IOException("Use GRCh37, CADD version 1.3, database HGMD and ci 95 at row " + row.getRecordNumber());
    }

    private static String gene(String label) throws IOException {
        if (label.equals(".") || label.equals("NA") || label.matches(".*[\\s,;|].*"))
            throw new IOException("Provide one gene symbol per row");
        return label;
    }

    private static BigDecimal score(String text) throws IOException {
        if (text.length()>64 || !text.matches("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?"))
            throw new IOException("Expected a nonnegative CADD PHRED decimal score, found " + text);
        return new BigDecimal(text);
    }

    private static Variant variant(org.apache.commons.csv.CSVRecord row) throws IOException {
        String contig = field(row,"chrom");
        String chrom = contig.startsWith("chr") ? contig.substring(3) : contig;
        int pos = positive(field(row,"pos"),"one-based position");
        String ref = field(row,"ref"), alt = field(row,"alt");
        if (!chrom.matches("(?:[1-9]|1[0-9]|2[0-2]|X|Y)") || !ref.matches("[ACGT]+")
                || !alt.matches("[ACGT]+") || ref.equals(alt))
            throw new IOException("Expected a GRCh37 nuclear chromosome and distinct uppercase DNA alleles at row " + row.getRecordNumber());
        return new Variant(chrom,pos,ref,alt);
    }

    private static void apply(Path variants, Map<String,Threshold> thresholds, Path dir,
                              Map<String,Object> manifest, List<String> warnings) throws IOException {
        Map<String,Gene> genes = new LinkedHashMap<>();
        long total = 0, noScore = 0, noCutoff = 0, measured = 0;
        try (var table = open(variants,"gene","chrom","pos","ref","alt","cadd_phred");
             var out = output(dir,"variants.tsv","gene","chrom","pos","ref","alt","cadd_phred","msc","evidence","status")) {
            for (var row : table) {
                profile(row);
                String gene = gene(field(row,"gene"));
                Variant v = variant(row);
                Gene group = genes.computeIfAbsent(gene,unused -> new Gene());
                if (!group.variants.add(v)) throw new IOException("Duplicate variant for " + gene + " at row " + row.getRecordNumber());
                String text = field(row,"cadd_phred");
                BigDecimal x = (text.equals(".") || text.equals("NA")) ? null : score(text);
                Threshold cutoff = thresholds.get(gene);
                if (x==null) noScore++;
                if (cutoff==null) noCutoff++;
                String status;
                if (cutoff==null) status = x==null ? "missing_both" : "missing_threshold";
                else if (x==null) status = "missing_score";
                else {
                    measured++;
                    group.assessed++;
                    boolean pass = x.compareTo(cutoff.score)>=0;
                    if (pass) group.passing++;
                    status = pass ? "meets_cutoff" : "below_cutoff";
                }
                out.printRecord(gene,v.chrom,v.pos,v.ref,v.alt,text,cutoff==null ? "NA" : cutoff.score,
                        cutoff==null ? "NA" : cutoff.source,status);
                total++;
            }
        }
        if (total==0) throw new IOException("Supply at least one scored variant row");
        int selected = 0;
        try (var out = output(dir,"genes.tsv","gene","total","assessed","unassessed","meets_cutoff","status")) {
            for (var entry : genes.entrySet()) {
                Gene g = entry.getValue();
                int n = g.variants.size();
                if (g.passing>0) selected++;
                out.printRecord(entry.getKey(),n,g.assessed,n-g.assessed,g.passing,
                        g.passing>0 ? "prioritized" : g.assessed<n ? "unresolved" : "below_cutoff");
            }
        }
        manifest.put("variant_gene_rows",total);
        manifest.put("assessed",measured);
        manifest.put("genes",genes.size());
        manifest.put("prioritized_genes",selected);
        if (noScore>0) warnings.add(noScore + " rows lack scores. Supply matching CADD 1.3 PHRED values.");
        if (noCutoff>0) warnings.add(noCutoff + " rows lack gene thresholds. Check symbols and the MSC reference.");
        if (measured==0) warnings.add("No variants could be assessed. Resolve missing inputs before using these tables.");
    }
}
