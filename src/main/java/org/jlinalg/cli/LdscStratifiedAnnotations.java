/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import static org.jlinalg.cli.LdscStratifiedPlan.*;

/** Accumulate A' A over the frequency-selected reference, independent of GWAS coverage. */
record LdscStratifiedAnnotations(long universe, double[][] products, boolean binary,
                                 LdscTauStatistics.Reference moments) {
    static LdscStratifiedAnnotations load(LdscStratifiedPlan plan, Inputs inputs,
            List<List<String>> labels, double[] m, int[] keep, long[] positions,
            Map<String,Integer> ids, Map<String,Object> meta, List<String> warnings) throws IOException {
        if (!plan.all() && plan.split() != plan.splitFreq())
            throw new IOException("Use the same chromosome layout for annotation and frequency prefixes");
        var sums = new Accumulator(m.length, keep);
        var seen = new HashSet<String>();
        var headers = new ArrayList<List<String>>();
        int scored = 0;
        long total = 0;
        double[] row = new double[m.length];
        for (int part = 1; part <= plan.parts(); part++) {
            int chr = plan.split() ? part : 0;
            try (var readers = new Readers()) {
                var tables = new ArrayList<Table>();
                for (String base : plan.prefixes()) {
                    var t = readers.open(inputs, part(base, chr) + ".annot", chr, false);
                    if (part == 1) headers.add(t.labels);
                    else if (!headers.get(tables.size()).equals(t.labels))
                        throw t.bad("Annotation names or order differ between chromosomes");
                    var scores = labels.get(tables.size());
                    if (t.labels.size() != scores.size()) throw t.bad("Annotation and score widths differ");
                    for (int j = 0; j < scores.size(); j++) {
                        String x = scores.get(j), annotation = t.labels.get(j);
                        if (!x.equals(annotation + "L2") && !x.equals(annotation)
                                && !(x.equals("L2") && scores.size() == 1))
                            throw t.bad("Check annotation order for " + x + " and " + annotation);
                    }
                    tables.add(t);
                }
                var freq = plan.all() ? null : readers.open(inputs, part(plan.freq(), chr) + ".frq", chr, true);
                Table first = tables.get(0);
                while (first.next()) {
                    total++;
                    if (!seen.add(first.id)) throw first.bad("Duplicate annotation SNP " + first.id);
                    Integer offset = ids.get(first.id);
                    if (offset != null) {
                        if (positions[offset] != first.locus)
                            throw first.bad("LD coordinates disagree for " + first.id);
                        scored++;
                    }
                    int col = 0;
                    for (var table : tables) {
                        if (table != first) table.align(first);
                        for (int j = 0; j < table.data.length; j++) row[col++] = table.get(j);
                    }
                    sums.chromosome((int)(first.locus >>> 32), row);
                    if (freq != null) {
                        freq.align(first);
                        double f = freq.get(0);
                        if (f < 0 || f > 1) throw freq.bad("Expected frequency in [0,1]");
                        if (f <= .05 || f >= .95) continue;
                    }
                    sums.add(row);
                }
                for (int i = 1; i < tables.size(); i++) tables.get(i).end();
                if (freq != null) freq.end();
            }
        }
        if (scored != ids.size()) throw new IOException("Missing " + (ids.size() - scored)
                + " LD markers from the full annotations. Check panel and build");
        meta.put("annotation_rows", total);
        meta.put("eligible_annotation_rows", sums.universe);
        return sums.finish(m, warnings, !plan.all());
    }

    /** Only nonzero annotation pairs need multiplication. Retain compensation for dense scores. */
    private static final class Accumulator {
        final int[] keep, active;
        final double[] sums, correction, magnitude;
        final boolean[] binary;
        final double[][] products, error;
        final LdscTauStatistics.Moments eligible;
        final LdscTauStatistics.Moments[] chromosomes = new LdscTauStatistics.Moments[23];
        long universe;

        Accumulator(int width, int[] keep) {
            this.keep = keep;
            eligible = new LdscTauStatistics.Moments(keep.length);
            active = new int[keep.length];
            sums = new double[width];
            magnitude = new double[width];
            correction = new double[width];
            binary = new boolean[width];
            Arrays.fill(binary, true);
            products = new double[keep.length][keep.length];
            error = new double[keep.length][keep.length];
        }

        private static void accumulate(double[] a, double[] c, int j, double x) {
            double y = x - c[j];
            double next = a[j] + y;
            c[j] = (next - a[j]) - y;
            a[j] = next;
        }

        void chromosome(int chr, double[] values) {
            if (chromosomes[chr] == null) chromosomes[chr] = new LdscTauStatistics.Moments(keep.length);
            chromosomes[chr].add(values, keep);
        }

        void add(double[] values) {
            eligible.add(values, keep);
            universe++;
            for (int j = 0; j < values.length; j++) {
                double v = values[j];
                if (v == 0) continue;
                if (v != 1) binary[j] = false;
                magnitude[j] += Math.abs(v);
                accumulate(sums, correction, j, v);
            }
            int n = 0;
            for (int i = 0; i < keep.length; i++) {
                double v = values[keep[i]];
                if (v == 0) continue;
                active[n++] = i;
                for (int k = 0; k < n; k++) {
                    int j = active[k];
                    accumulate(products[i], error[i], j, v * values[keep[j]]);
                }
            }
        }

        LdscStratifiedAnnotations finish(double[] m, List<String> warnings, boolean common) throws IOException {
            if (universe == 0) throw new IOException("No annotation variants survived the frequency mask");
            for (int j = 0; j < m.length; j++) {
                double tolerance = binary[j] ? 0 : 1e-7 * Math.max(1, magnitude[j]);
                if (!Double.isFinite(sums[j]) || !Double.isFinite(magnitude[j]) || Math.abs(sums[j] - m[j]) > tolerance)
                    throw new IOException("Annotation sum " + sums[j] + " disagrees with M " + m[j]
                            + " at column " + (j + 1) + ". Verify frequency panel, column order and M files");
            }
            boolean discrete = true;
            for (int i = 0; i < keep.length; i++) {
                discrete &= binary[keep[i]];
                for (int j = 0; j <= i; j++) {
                    if (!Double.isFinite(products[i][j])) throw new IOException("Annotation product overflow");
                    products[j][i] = products[i][j];
                }
            }
            if (!discrete) warnings.add("Quantitative annotations detected. Overlap uses weighted sums and "
                    + "cross-products. Interpret these ratios in the original annotation units, not as set sizes.");
            for (int j : keep) if (m[j] < 0) {
                warnings.add("Negative annotation sum. LDSC divides the enrichment error by the signed "
                        + "annotation proportion. Do not use a negative enrichment_se for inference. "
                        + "Check the annotation units and use the coefficient and its standard error.");
                break;
            }
            return new LdscStratifiedAnnotations(universe, products, discrete,
                    LdscTauStatistics.reference(eligible, chromosomes, keep.length, common));
        }
    }
}
