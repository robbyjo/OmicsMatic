/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.LdakBedDataset;

/** Single-chromosome WGS LD scores following Yengo's basic_ldsc (Zenodo 16550864 v1). */
final class LdscWgsScores {
    static final Set<String> OPTIONS = Set.of("bfile", "window-bp", "out");
    static final String HELP = """
            ldsc-tools wgs-ld-scores --bfile PLINK_PREFIX --out NEW [--window-bp 10000000]
              Supply one bp-sorted chromosome in diploid variant-major BED/BIM/FAM with unique IDs.
              Each score includes its own site and both endpoints of the +/- bp window. Called
              genotypes are standardized per site and missing calls contribute zero after centering.
              The denominator for both r and its correction is the total number of samples.
              scores.tsv preserves every site. pass_gt_one tests the six-significant-digit score
              emitted by the original C++ writer. Undefined scores have status UNDEFINED.
            """;
    private static final MathContext PRINT_PRECISION = new MathContext(6, RoundingMode.HALF_EVEN);

    private LdscWgsScores() {}

    private static final class Site {
        final LdakBedDataset.Variant variant;
        final long position;
        final int called;
        final double frequency;
        final double[] scaled;
        int neighbors;
        double sum;

        Site(LdakBedDataset.Variant variant, long position, double[] calls) {
            this.variant = variant;
            this.position = position;
            this.scaled = calls;
            int count = 0;
            double first = 0, second = 0;
            for (double v : calls) {
                if (Double.isNaN(v)) continue;
                count++;
                first += v;
                second += v * v;
            }
            called = count;
            double mean = first / count;
            frequency = mean / 2.0;
            double sd = Math.sqrt(second / count - mean * mean);
            for (int i = 0; i < calls.length; i++) {
                calls[i] = Double.isNaN(calls[i]) ? 0.0 : (calls[i] - mean) / sd;
            }
        }

        double contribution(Site other, double inverseN) {
            double dot = 0;
            for (int i = 0; i < scaled.length; i++) dot += scaled[i] * other.scaled[i];
            double r = inverseN * dot;
            double r2 = r * r;
            return r2 - inverseN * (1 - r2);
        }

        boolean write(VariantScoreAnalysis.TableWriter writer) throws IOException {
            boolean defined = Double.isFinite(sum);
            // C++ ostream defaults to six significant digits. Downstream site filtering reads that output.
            double printed = defined ? new BigDecimal(sum).round(PRINT_PRECISION).doubleValue() : Double.NaN;
            writer.printRecord(variant.chromosome(), position, variant.id(), variant.allele1(), frequency,
                    called, sum, printed, neighbors, defined ? Boolean.toString(printed > 1) : "NA",
                    defined ? "DEFINED" : "UNDEFINED");
            return defined;
        }
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path prefix = Path.of(FollowupSupport.required(options, "bfile")).toAbsolutePath().normalize();
        int window;
        try { window = Integer.parseInt(options.getOrDefault("window-bp", "10000000")); }
        catch (NumberFormatException e) { throw new IOException("--window-bp requires a nonnegative integer.", e); }
        if (window < 0) throw new IOException("--window-bp requires a nonnegative integer.");
        var pins = new LinkedHashMap<String,Impute5Original.Pin>();
        for (String ext : List.of("bed", "bim", "fam"))
            pins.put(ext, Impute5Original.Pin.read(Path.of(prefix + "." + ext)));
        int missingScores = 0;
        try (var dataset = LdakBedDataset.open(prefix, null);
             var writer = VariantScoreAnalysis.output(out, "scores.tsv", "chrom", "pos", "variant", "allele1",
                     "allele1_frequency", "called", "ld_score", "ld_score_printed", "n_snps", "pass_gt_one", "status")) {
            int n = dataset.samples().size();
            double inverseN = 1.0 / n;
            String chromosome = dataset.selectedVariants().get(0).chromosome();
            var active = new ArrayDeque<Site>();
            long previous = -1;
            long pairs = 0;
            for (var variant : dataset.selectedVariants()) {
                if (!variant.chromosome().equals(chromosome))
                    throw new IOException("Use one chromosome per input, as in the original submitted jobs.");
                long position;
                try { position = Long.parseLong(variant.position()); }
                catch (NumberFormatException e) { throw new IOException("Invalid BIM position at " + variant.id(), e); }
                if (position < 0 || position < previous || position > Integer.MAX_VALUE - window)
                    throw new IOException("BIM positions must be sorted, nonnegative and within the original signed integer window range: " + variant.id());
                previous = position;
                while (!active.isEmpty() && position - active.getFirst().position > window) {
                    if (!active.removeFirst().write(writer)) missingScores++;
                }
                Site next = new Site(variant, position, dataset.readAllele1Dosages(variant));
                for (Site left : active) {
                    double term = left.contribution(next, inverseN);
                    left.sum += term;
                    next.sum += term;
                    left.neighbors++;
                    next.neighbors++;
                }
                pairs += active.size() + 1L;
                next.sum += next.contribution(next, inverseN);
                next.neighbors++;
                active.addLast(next);
            }
            for (Site site : active) if (!site.write(writer)) missingScores++;
            manifest.put("samples", n);
            manifest.put("variants", dataset.selectedVariants().size());
            manifest.put("chromosome", chromosome);
            manifest.put("distinct_pairs_including_self", pairs);
        }
        for (var entry : pins.entrySet()) {
            entry.getValue().check();
            manifest.put(entry.getKey() + "_sha256", entry.getValue().sha256());
        }
        manifest.put("window_bp", window);
        manifest.put("undefined_scores", missingScores);
        if (missingScores > 0) warnings.add(missingScores + " LD scores are undefined. A called constant site produces a nonfinite standardized value and can affect its entire window; inspect scores.tsv.");
    }
}
