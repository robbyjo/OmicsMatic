/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Computes getRsq's finite-sample-corrected sum of squared dosage correlations per TSS window. */
final class PhmLdScores {
    private PhmLdScores() {}
    static final Set<String> OPTIONS = Set.of("dosages","tss","window","out");
    static final String HELP = """
            phm ld-scores --dosages DOSAGES.tsv[.gz] --tss SITES.tsv[.gz] --out NEW
              Use a position-sorted reference table with chrom, pos, variant followed by at least three
              named samples with complete diploid dosages. Every reference row in each cis window enters
              the LD calculation. Default --window 500000 bases on each side. Output ld.tsv.
            """;
    record Dosage(String id, double[] centered, double length) {}

    private static Dosage dosage(CSVRecord row, List<String> samples) throws IOException {
        var xs = new double[samples.size()];
        double sum = 0;
        for (int i = 0; i < xs.length; i++) {
            xs[i] = PhmTables.number(row, samples.get(i));
            if (xs[i] < 0 || xs[i] > 2) throw new IOException("Reference dosage outside [0,2] at row " + row.getRecordNumber());
            sum += xs[i];
        }
        double mean = sum / xs.length, squares = 0;
        for (int i = 0; i < xs.length; i++) {
            xs[i] -= mean;
            squares += xs[i] * xs[i];
        }
        return new Dosage(PhmTables.field(row, "variant"), xs, Math.sqrt(squares));
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var genotypes = PhmTables.input(opts, "dosages");
        var tss = PhmTables.input(opts, "tss");
        var loci = PhmTables.loci(tss.path());
        int width = FollowupSupport.integer(opts, "window", 500000, 1, Integer.MAX_VALUE);
        long records = 0, constant = 0, empty = 0;
        try (var table = PhmTables.open(genotypes.path(), "chrom", "pos", "variant");
             var writer = VariantScoreAnalysis.output(out, "ld.tsv", "feature", "chrom", "pos", "variant", "ld_score")) {
            List<String> samples = table.getHeaderNames().stream().filter(k -> !List.of("chrom","pos","variant").contains(k)).toList();
            if (samples.size() < 3) throw new IOException("Finite-sample LD correction requires at least three reference samples");
            var windows = new PhmWindows<>(table, r -> dosage(r, samples));
            for (var locus : loci) {
                var selected = List.copyOf(windows.at(locus, width));
                if (selected.isEmpty()) empty++;
                var scores = new double[selected.size()];
                for (int i = 0; i < selected.size(); i++) {
                    Dosage x = selected.get(i).value();
                    if (x.length() == 0) { constant++; scores[i] = -1.0 / (samples.size() - 2); continue; }
                    scores[i] += 1;
                    for (int j = i + 1; j < selected.size(); j++) {
                        Dosage y = selected.get(j).value();
                        if (y.length() == 0) continue;
                        double dot = 0;
                        for (int k = 0; k < samples.size(); k++) dot += x.centered()[k] * y.centered()[k];
                        double r = dot / (x.length() * y.length());
                        double r2 = r * r;
                        double contribution = r2 - (1 - r2) / (samples.size() - 2);
                        scores[i] += contribution;
                        scores[j] += contribution;
                    }
                }
                for (int i = 0; i < scores.length; i++) {
                    var v = selected.get(i);
                    writer.printRecord(locus.feature(), locus.chrom(), v.pos(), v.value().id(), scores[i]);
                    records++;
                }
            }
            manifest.put("reference_samples", samples.size());
        }
        if (constant > 0) warnings.add(constant + " constant dosage rows across gene windows had undefined correlations. Review reference allele variation and ld.tsv.");
        if (empty > 0) warnings.add(empty + " TSS windows contained no reference rows. Check the genome build and panel coverage.");
        genotypes.check(); tss.check();
        manifest.put("window_each_side_bp", width);
        manifest.put("genes", loci.size());
        manifest.put("gene_reference_pairs", records);
        manifest.put("dosages_sha256", genotypes.sha256());
        manifest.put("tss_sha256", tss.sha256());
    }
}
