/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class SpatialModuleMeans {
    private record Group(String module, String cluster) {}
    private record Sample(Group group, String id) {}
    private record Spot(String module, String sample, String barcode) {}
    private static final class Mean {
        final DoubleSummaryStatistics stats = new DoubleSummaryStatistics();
        int rows;
        void add(double x) { rows++; if (!Double.isNaN(x)) stats.accept(x); }
        double mean() { return stats.getCount() == 0 ? Double.NaN : stats.getAverage(); }
    }
    private SpatialModuleMeans() {}
    static String run(Path input, Path dest) throws IOException {
        var bySample = new LinkedHashMap<Sample,Mean>();
        var spots = new HashSet<Spot>();
        try (var reader = Files.newBufferedReader(input)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Missing TSV header");
            var names = Arrays.asList(header.split("\t", -1));
            var keys = List.of("module","barcode","sample","cluster","PC1");
            if (!names.containsAll(keys) || names.size() != new HashSet<>(names).size())
                throw new IOException("Expected unique fields including module, barcode, sample, cluster and PC1");
            int[] indexes = keys.stream().mapToInt(names::indexOf).toArray();
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length != names.size()) throw new IOException("Invalid TSV width");
                String module = row[indexes[0]], barcode = row[indexes[1]], sample = row[indexes[2]], cluster = row[indexes[3]];
                if (module.isBlank() || barcode.isBlank() || sample.isBlank() || cluster.isBlank())
                    throw new IOException("Every spot needs module, barcode, sample and cluster IDs");
                if (!spots.add(new Spot(module, sample, barcode))) throw new IOException("Repeated barcode in module/sample: " + barcode);
                String score = row[indexes[4]];
                double value = score.isBlank() || score.equals("NA") ? Double.NaN : Double.parseDouble(score);
                if (Double.isInfinite(value)) throw new IOException("Infinite PC1 value at " + barcode);
                bySample.computeIfAbsent(new Sample(new Group(module, cluster), sample), k -> new Mean()).add(value);
            }
        }
        if (spots.isEmpty()) throw new IOException("No module scores");
        var groups = new LinkedHashMap<Group,Mean>();
        try (var out = Files.newBufferedWriter(dest.resolve("sample-means.tsv"))) {
            out.write("module\tcluster\tsample\tspots\tobserved_scores\tmean_PC1\n");
            for (var e : bySample.entrySet()) {
                var s = e.getKey(); var m = e.getValue();
                out.write(s.group.module + "\t" + s.group.cluster + "\t" + s.id + "\t" + m.rows
                        + "\t" + m.stats.getCount() + "\t" + m.mean() + "\n");
                groups.computeIfAbsent(s.group, k -> new Mean()).add(m.mean());
            }
        }
        try (var out = Files.newBufferedWriter(dest.resolve("cluster-means.tsv"))) {
            out.write("module\tcluster\tsamples\tsamples_with_scores\tmean_PC1\n");
            for (var e : groups.entrySet()) {
                var g = e.getKey(); var m = e.getValue();
                out.write(g.module + "\t" + g.cluster + "\t" + m.rows + "\t" + m.stats.getCount() + "\t" + m.mean() + "\n");
            }
        }
        return "Scores are first averaged within each sample and cluster. Each nonmissing sample mean contributes equally to the cluster mean. Groups containing only missing PC1 values are reported as NaN.";
    }
}
