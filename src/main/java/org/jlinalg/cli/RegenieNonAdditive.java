/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.RegenieX;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.FollowupSupport.*;

/** Score the designated ALLELE1 after ordinary allele-count and INFO checks. */
final class RegenieNonAdditive {
    private final boolean recessive, requireMinor;
    private final double minHoms;
    private final long[] homozygotes, heterozygotes;
    private double mean;
    private boolean missingFast;

    private RegenieNonAdditive(boolean recessive, boolean requireMinor, double minHoms, int size) {
        this.recessive = recessive;
        this.requireMinor = requireMinor;
        this.minHoms = minHoms;
        homozygotes = new long[size];
        heterozygotes = new long[size];
    }

    static RegenieNonAdditive read(Map<String,String> options, boolean skip, boolean bgen, int n,
                                  Map<String,Object> manifest, List<String> warnings) throws IOException {
        String test = options.getOrDefault("test", "additive");
        if (options.containsKey("min-homs") && !test.equals("recessive"))
            throw new IOException("Use --min-homs only with --test recessive");
        if (test.equals("additive")) {
            if (options.containsKey("require-minor"))
                throw new IOException("Use --require-minor only with --test recessive or dominant");
            return null;
        }
        if (!test.equals("recessive") && !test.equals("dominant"))
            throw new IOException("Choose --test additive, dominant or recessive");
        if (skip) throw new IOException("Remove --skip-dosage-comp true for dominant and recessive tests");
        double min = number(options, "min-homs", 0);
        if (!Double.isFinite(min) || min < 0)
            throw new IOException("Specify a finite nonnegative --min-homs");
        boolean minor = bool(options, "require-minor", false);
        manifest.put("require_minor", minor);
        if (test.equals("recessive")) manifest.put("min_homs", min);
        warnings.add("CHECK ALLELE1. " + test + " coding follows --allele-order. "
                + (minor ? "Major tested alleles are excluded. " : "For minor alleles only, use --require-minor true. ")
                + "Review inheritance.tsv before interpretation. "
                + (bgen ? "BGEN sums are expected counts from genotype probabilities. " : "")
                + "Missing calls use the observed model mean after coding.");
        if ("firth-approx".equals(options.get("correction")))
            warnings.add("VERIFY SPARSE FITS. REGENIE 4.1.3 can report TEST_FAIL where Java approximate Firth "
                    + "converges. Check rare genotype groups, compare full Firth and retain upstream failures.");
        return new RegenieNonAdditive(test.equals("recessive"), minor, min, bgen ? n : 0);
    }

    TableWriter open(Path dir) throws IOException {
        return VariantScoreAnalysis.output(dir, "inheritance.tsv", "CHROM", "GENPOS", "ID", "ALLELE1",
                "TEST", "N_OBSERVED", "MODEL_SUM", "MODEL_MEAN", "HOM_ALLELE1", "ALLELE1_IS_MINOR");
    }

    String label() { return recessive ? "REC" : "DOM"; }
    double mean() { return mean; }

    // An additive dosage alone cannot distinguish heterozygotes from uncertain homozygotes.
    void probabilities(int index, long hom, long het) {
        homozygotes[index] = hom;
        heterozygotes[index] = het;
    }

    String recode(TableWriter audit, int chr, int pos, String id, String allele, double[] g, int observed,
                  int bits, RegenieX.Counts x, byte[] sex) throws IOException {
        boolean haploid = x != null && (x.region() == RegenieX.Region.NONPAR || x.region() == RegenieX.Region.LEGACY_X);
        if (bits == 8 && observed < g.length) missingFast = true;
        long unit = bits == 0 ? 1 : (1L << bits) - 1;
        long sum = 0, homo = 0, balance = 0;
        for (int i = 0; i < g.length; i++) {
            if (Double.isNaN(g[i])) continue;
            long hom = bits == 0 ? (g[i] == 2 ? 1 : 0) : homozygotes[i];
            long het = bits == 0 ? (g[i] == 1 ? 1 : 0) : heterozygotes[i];
            // Compare AC with AN/2 on the probability grid. Preserve exact ties and threshold equality.
            balance += (2 * hom + het - unit) * (haploid && sex[i] == 1 ? 1 : 2);
            long coded = recessive ? hom : hom + het;
            homo += hom;
            sum += coded;
            g[i] = coded / (double) unit;
        }
        double total = sum / (double) unit;
        mean = total / observed;
        audit.printRecord(chr, pos, id, allele, label(), observed, total, RegenieDosage.field(mean),
                homo / (double) unit, observed == 0 ? "NA" : balance <= 0 ? "YES" : "NO");
        if (requireMinor && balance > 0) return "ALLELE1_MAJOR";
        if (recessive && total < minHoms) return "LOW_HOMS";
        return mean < 1e-6 ? "LOW_MODEL_MEAN" : null;
    }

    void finish(long xRows, List<String> warnings) {
        if (missingFast) warnings.add("REGENIE 2.2.4. Missing 8-bit BGEN calls can shift genotype assignments "
                + "in its fast non-additive reader. Java retains sample alignment. Check against a later release.");
        if (xRows > 0) warnings.add("CHECK X CODING. Diploid-coded male calls can contribute to HOM_ALLELE1 "
                + "in hemizygous regions. Verify the analysis population and ploidy assumptions.");
    }
}
