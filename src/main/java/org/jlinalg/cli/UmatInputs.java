/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.UmapTables.*;

/** Explicit order and ID-aligned inputs for the adjacent-stage neighborhood calculation. */
final class UmatInputs {
    private UmatInputs() {}

    record Stages(List<String> order, int[] labels, int[][] members) {
        // Merge in original matrix order to preserve the tie rule within each pair.
        int[] pair(int at) {
            int[] a = members[at], b = members[at+1], result = new int[a.length+b.length];
            int i = 0, j = 0;
            for (int k = 0; k < result.length; k++)
                result[k] = j == b.length || (i < a.length && a[i] < b[j]) ? a[i++] : b[j++];
            return result;
        }
    }

    static Stages stages(List<String> ids, Path assignments, Path orderFile) throws IOException {
        var levels = new LinkedHashMap<String,Integer>();
        try (var in = textReader(orderFile)) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.contains("\t") || levels.putIfAbsent(label(line), levels.size()) != null)
                    throw new IOException("Supply one unique stage per line in --stage-order without a header");
            }
        }
        if (levels.size() < 2) throw new IOException("Supply at least two stages in --stage-order");
        var keyed = new HashMap<String,Integer>();
        int[] sizes = new int[levels.size()];
        try (var in = textReader(assignments)) {
            if (!"obs_id\tstage_id".equals(in.readLine()))
                throw new IOException("Require tab-separated obs_id and stage_id in --stages");
            for (String line; (line = in.readLine()) != null;) {
                String[] row = fields(line,2);
                Integer level = levels.get(row[1]);
                if (level == null) throw new IOException("Unknown stage " + row[1] + ". Check --stage-order");
                if (keyed.put(label(row[0]),level) != null) throw new IOException("Duplicate stage assignment for " + row[0]);
                sizes[level]++;
            }
        }
        int[][] members = new int[levels.size()][];
        int[] labels = new int[ids.size()];
        for (var e : levels.entrySet()) {
            int i = e.getValue();
            if (sizes[i] == 0) throw new IOException("No observations for stage " + e.getKey() + ". Verify the intended order");
            members[i] = new int[sizes[i]];
        }
        Arrays.fill(sizes,0);
        for (int i = 0; i < labels.length; i++) {
            Integer level = keyed.remove(ids.get(i));
            if (level == null) throw new IOException("Missing stage assignment for " + ids.get(i));
            labels[i] = level;
            members[level][sizes[level]++] = i;
        }
        if (!keyed.isEmpty()) throw new IOException("Extra stage assignments. Match --stages to the observation IDs");
        return new Stages(List.copyOf(levels.keySet()),labels,members);
    }

    static int half(Path path, List<String> columns, String precision) throws IOException {
        if (!Set.of("float32","float64").contains(precision))
            throw new IOException("Use --variance-precision float32 or float64");
        int count = 0;
        double sum = 0;
        try (var in = textReader(path)) {
            if (!"component\tvariance_ratio".equals(in.readLine()))
                throw new IOException("Require tab-separated component and variance_ratio in --variance-ratios");
            for (String name : columns) {
                String line = in.readLine();
                if (line == null) throw new IOException("Missing variance ratio for " + name);
                String[] row = fields(line,2);
                if (!name.equals(row[0])) throw new IOException("Align variance ratios to matrix column " + name);
                double v = UmapTables.number(row[1]);
                if (v < 0 || v > 1) throw new IOException("Supply variance fractions in [0,1]");
                sum = precision.equals("float32") ? (float)sum + (float)v : sum + v;
                if (sum < .5) count++;
            }
            if (in.readLine() != null) throw new IOException("Unexpected component after the last matrix column");
        }
        if (sum > 1.00001) throw new IOException("Variance fractions exceed one. Check the PCA denominator");
        if (count == 0) throw new IOException("No PC has cumulative variance strictly below one half. Check --variance-ratios");
        if (count == columns.size()) throw new IOException("Supply additional PCs and ratios to reach half of total variance");
        return count;
    }

    static List<Pin> ranks(Path file, List<String> order) throws IOException {
        var ranks = new ArrayList<Pin>();
        var paths = new HashSet<Path>();
        try (var in = textReader(file)) {
            if (!"left_stage\tright_stage\tpath".equals(in.readLine()))
                throw new IOException("Require left_stage, right_stage and path in --pair-knn separated by tabs");
            for (int i = 0; i + 1 < order.size(); i++) {
                String line = in.readLine();
                if (line == null) throw new IOException("Missing rank table for stage pair " + (i+1));
                String[] row = fields(line,3);
                if (!order.get(i).equals(row[0]) || !order.get(i+1).equals(row[1]) || row[2].isBlank())
                    throw new IOException("Require consecutive stage pairs in the supplied order with paths. Check pair " + (i+1));
                Pin pin = Pin.read(file.resolveSibling(row[2]).normalize());
                if (!paths.add(pin.path().toRealPath())) throw new IOException("Duplicate rank file " + row[2]);
                ranks.add(pin);
            }
            if (in.readLine() != null) throw new IOException("Unexpected extra stage pair in --pair-knn");
        }
        return ranks;
    }
}
