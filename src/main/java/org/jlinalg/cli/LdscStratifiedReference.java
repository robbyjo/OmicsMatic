/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.xwas.StratifiedLdsc;
import static org.jlinalg.cli.LdscStratifiedPlan.*;
import static org.jlinalg.xwas.LdscHeritability.MAXIMUM_ROWS;

/** Assemble LD scores in the original panel order before applying weight or GWAS restrictions. */
record LdscStratifiedReference(List<String> names, double[] counts, double[][] ld,
        LdscBatchTables.Reference panel, LdscStratifiedAnnotations annotations) {

    static LdscStratifiedReference load(LdscStratifiedPlan plan, Inputs inputs, Map<String,Object> meta,
                                         List<String> warnings) throws IOException {
        var builder = new Builder(plan, inputs);
        for (int part = 1; part <= plan.parts(); part++) builder.scores(plan.split() ? part : 0);
        var columns = builder.select(warnings);
        var annotations = plan.overlap() ? LdscStratifiedAnnotations.load(plan, inputs, builder.labels,
                builder.counts, columns, builder.coordinates, builder.ids, meta, warnings) : null;
        for (int part = 1; part <= (plan.splitWeights() ? 22 : 1); part++)
            builder.weights(plan.splitWeights() ? part : 0);
        return builder.finish(columns, annotations, meta, warnings);
    }

    private static final class Builder {
        final LdscStratifiedPlan plan;
        final Inputs inputs;
        final List<List<String>> labels = new ArrayList<>();
        final List<String> names = new ArrayList<>();
        final List<double[]> rows = new ArrayList<>();
        final Map<String,Integer> ids = new HashMap<>();
        final Set<String> outside = new HashSet<>();
        long[] coordinates = new long[1024];
        double[] weights = new double[1024];
        String weightLabel;
        double[] counts;
        boolean[] varied;

        Builder(LdscStratifiedPlan plan, Inputs inputs) {
            this.plan = plan;
            this.inputs = inputs;
        }

        void scores(int chr) throws IOException {
            try (var readers = new Readers()) {
                var parts = new ArrayList<Table>();
                for (String prefix : plan.prefixes()) {
                    var table = readers.open(inputs, part(prefix, chr) + ".l2.ldscore", chr, false);
                    int p = parts.size();
                    if (counts == null) {
                        labels.add(table.labels);
                        for (String column : table.labels) names.add(column + "_" + p);
                    } else if (!labels.get(p).equals(table.labels))
                        throw table.bad("LD column order differs between chromosomes");
                    parts.add(table);
                }
                if (names.size() > StratifiedLdsc.MAXIMUM_ANNOTATIONS)
                    throw new IOException("Use at most 256 annotation scores");
                if (counts == null) {
                    counts = new double[names.size()];
                    varied = new boolean[counts.length];
                }
                if (plan.explicitM() == null) readM(chr);
                var first = parts.get(0);
                while (first.next()) {
                    int n = rows.size();
                    if (n >= MAXIMUM_ROWS || (n + 1L) * counts.length > 256_000_000L)
                        throw first.bad("LD design exceeds two million rows or 256 million cells");
                    if (ids.putIfAbsent(first.id, n) != null) throw first.bad("Duplicate SNP " + first.id);
                    if (n == coordinates.length) {
                        coordinates = Arrays.copyOf(coordinates, 2 * n);
                        weights = Arrays.copyOf(weights, 2 * n);
                    }
                    coordinates[n] = first.locus;
                    weights[n] = Double.NaN;
                    double[] row = new double[counts.length];
                    int j = 0;
                    for (var t : parts) {
                        if (t != first) t.align(first);
                        for (int i = 0; i < t.data.length; i++, j++) {
                            row[j] = t.get(i);
                            if (n > 0 && row[j] != rows.get(0)[j]) varied[j] = true;
                        }
                    }
                    rows.add(row);
                }
                for (int i = 1; i < parts.size(); i++) parts.get(i).end();
            }
        }

        private void readM(int chr) throws IOException {
            int offset = 0;
            for (int p = 0; p < labels.size(); p++) {
                String file = part(plan.prefixes().get(p), chr) + (plan.all() ? ".l2.M" : ".l2.M_5_50");
                try (var stream = FollowupSupport.textReader(inputs.file(file, false))) {
                    String line = stream.readLine();
                    if (line == null || stream.readLine() != null) throw new IOException("Require one M row in " + file);
                    String[] v = line.strip().split("\\s+");
                    if (v.length != labels.get(p).size()) throw new IOException("M width differs from scores in " + file);
                    for (String field : v) counts[offset++] += number(field, file);
                }
            }
        }

        int[] select(List<String> warnings) throws IOException {
            if (plan.explicitM() != null) {
                String[] v = plan.explicitM().split(",", -1);
                if (v.length != counts.length) throw new IOException("Supply one --m value per original LD column");
                for (int j = 0; j < v.length; j++) counts[j] = number(v[j], "--m");
            }
            int[] keep = new int[counts.length];
            int n = 0;
            for (int j = 0; j < counts.length; j++) {
                if (!Double.isFinite(counts[j])) throw new IOException("M total overflow for " + names.get(j));
                if (!varied[j]) {
                    warnings.add("Excluded constant LD column " + names.get(j) + " before either SNP join. Check the panel.");
                } else {
                    if (counts[j] == 0) throw new IOException("Zero annotation sum for " + names.get(j));
                    keep[n++] = j;
                }
            }
            if (n < 2) throw new IOException("Need at least two varying LD columns. For a single score use h2-batch");
            return Arrays.copyOf(keep, n);
        }

        void weights(int chr) throws IOException {
            try (var readers = new Readers()) {
                var t = readers.open(inputs, part(plan.weights(), chr) + ".l2.ldscore", chr, false);
                if (t.labels.size() != 1) throw t.bad("Require one regression weight score");
                if (weightLabel == null) weightLabel = t.labels.get(0);
                if (!weightLabel.equals(t.labels.get(0))) throw t.bad("Weight column changed");
                while (t.next()) {
                    double value = t.get(0);
                    Integer index = ids.get(t.id);
                    if (index == null) {
                        if (!outside.add(t.id)) throw t.bad("Duplicate off-panel weight SNP " + t.id);
                        if (outside.size() > MAXIMUM_ROWS) throw t.bad("Too many off-panel weights");
                    } else {
                        if (!Double.isNaN(weights[index])) throw t.bad("Duplicate weight SNP " + t.id);
                        if (coordinates[index] != t.locus) throw t.bad("Inconsistent weight coordinates for " + t.id);
                        weights[index] = value;
                    }
                }
            }
        }

        LdscStratifiedReference finish(int[] keep, LdscStratifiedAnnotations annotations,
                Map<String,Object> meta, List<String> warnings) throws IOException {
            var labelsKept = Arrays.stream(keep).mapToObj(names::get).toList();
            var m = Arrays.stream(keep).mapToDouble(i -> counts[i]).toArray();
            int n = 0;
            for (int i = 0; i < rows.size(); i++) if (!Double.isNaN(weights[i])) n++;
            if (n < 3) throw new IOException("Insufficient overlap between LD scores and weights");
            var snps = new String[n];
            var ld = new double[n][];
            var jointWeights = new double[n];
            for (var it = ids.entrySet().iterator(); it.hasNext();) {
                var entry = it.next();
                int index = entry.getValue();
                if (Double.isNaN(weights[index])) it.remove();
            }
            var original = new String[rows.size()];
            ids.forEach((id, i) -> original[i] = id);
            int r = 0;
            for (int i = 0; i < rows.size(); i++) {
                if (original[i] == null) continue;
                snps[r] = original[i];
                ids.put(snps[r], r);
                jointWeights[r] = weights[i];
                double[] source = rows.set(i, null);
                if (keep.length == source.length) ld[r] = source;
                else {
                    ld[r] = new double[keep.length];
                    for (int j = 0; j < keep.length; j++) ld[r][j] = source[keep[j]];
                }
                r++;
            }
            meta.put("original_ld_columns", names);
            meta.put("retained_ld_columns", labelsKept);
            meta.put("reference_rows_without_weights", rows.size() - n);
            meta.put("weights_without_reference", outside.size());
            meta.put("joint_reference_rows", n);
            if (rows.size() != n || !outside.isEmpty())
                warnings.add("Check panel coverage. LD-only markers " + (rows.size() - n) + ", weight-only markers " + outside.size() + ".");
            var panel = new LdscBatchTables.Reference(snps, new double[0], jointWeights, new byte[0], ids);
            return new LdscStratifiedReference(labelsKept, m, ld, panel, annotations);
        }
    }
}
