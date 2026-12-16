/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AltAnalyzeCli.id;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class AltAnalyzeProjection {
    private AltAnalyzeProjection() {}
    private record Ref(String cell, float x, float y) {}
    private record Placement(Ref first, Ref second, float dx, float dy, float x, float y) {}
    private record Bounds(double lower, double upper, float min, float max) {
        private static double quantile(double[] v, double q) {
            double pos = q * (v.length - 1);
            int i = (int) pos;
            return v[i] + (pos - i) * (v[(int) Math.ceil(pos)] - v[i]);
        }
        static Bounds of(double[] values) {
            Arrays.sort(values);
            double q1 = quantile(values, .25), q3 = quantile(values, .75);
            double pad = 1.5 * (q3 - q1);
            double lo = q1 - pad, hi = q3 + pad;
            double radius = (values[values.length - 1] - values[0]) / 2;
            if (radius == 0) radius = .05;
            return new Bounds(lo, hi, (float) (lo < hi ? lo : q1 - radius), (float) (lo < hi ? hi : q1 + radius));
        }
        boolean contains(float x) { return x >= (float) lower && x <= (float) upper; }
        float clip(float x) { return Math.max(min, Math.min(max, x)); }
    }

    static void run(Map<String,String> opts, Path reference, Path query, Path dir,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        String profile = FollowupSupport.required(opts, "profile");
        boolean successor = switch (profile) {
            case "study" -> false;
            case "altanalyze3" -> true;
            default -> throw new IOException("Use --profile study or altanalyze3");
        };
        int seed = Integer.parseInt(FollowupSupport.required(opts, "seed"));
        var rng = new AltAnalyzePcg64(seed);
        double jitter = FollowupSupport.number(opts, "jitter", .05);
        if (!(jitter >= 0 && jitter <= Float.MAX_VALUE)) throw new IOException("Use a finite nonnegative jitter in float range");
        Map<String,List<Ref>> atlas = new LinkedHashMap<>();
        var seen = new HashSet<String>();
        try (var t = open(reference, "cell", "group", "x", "y")) {
            for (var row : t) {
                String key = id(row, "cell");
                if (!seen.add(key)) throw new IOException("Duplicate reference cell " + key);
                float x = (float) number(field(row,"x"), "x"), y = (float) number(field(row,"y"), "y");
                if (!Float.isFinite(x) || !Float.isFinite(y)) throw new IOException("Use finite float coordinates");
                atlas.computeIfAbsent(id(row, "group"), k -> new ArrayList<>()).add(new Ref(key, x, y));
            }
        }
        Map<String,String> groups = new LinkedHashMap<>();
        Map<String,List<String>> byGroup = new HashMap<>();
        try (var t = open(query, "cell", "group")) {
            for (var row : t) {
                String key = id(row, "cell"), group = id(row, "group");
                if (!atlas.containsKey(group)) throw new IOException("Supply reference cells for group " + group);
                if (groups.put(key, group) != null) throw new IOException("Duplicate query cell " + key);
                byGroup.computeIfAbsent(group, k -> new ArrayList<>()).add(key);
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply at least one query cell");
        Map<String,Placement> placed = new HashMap<>();
        try (var summary = output(dir,"groups.tsv","group","reference","eligible","query","representatives","clip")) {
            for (var entry : atlas.entrySet()) {
                String group = entry.getKey();
                var refs = entry.getValue();
                var cells = byGroup.getOrDefault(group, List.of());
                Bounds bx = Bounds.of(refs.stream().mapToDouble(Ref::x).toArray());
                Bounds by = Bounds.of(refs.stream().mapToDouble(Ref::y).toArray());
                var pool = successor ? refs.stream().filter(r -> bx.contains(r.x) && by.contains(r.y)).toList() : refs;
                if (pool.isEmpty()) pool = refs;
                int n = pool.size();
                boolean dense = successor && cells.size() > 4L * n;
                summary.printRecord(group, refs.size(), n, cells.size(), dense ? 2 : 1, dense);
                // The vectorized provider draws the entire cluster before drawing offsets.
                Ref[] first = new Ref[cells.size()], second = new Ref[cells.size()];
                for (int i = 0; i < cells.size(); i++) {
                    if (dense && n > 1) {
                        // NumPy choice of two without replacement, then shuffle.
                        int a = rng.index(n - 1), b = rng.index(n);
                        if (a == b) b = n - 1;
                        boolean swap = rng.index(2) == 0;
                        first[i] = pool.get(swap ? b : a);
                        second[i] = pool.get(swap ? a : b);
                    } else {
                        first[i] = pool.get(rng.index(n));
                        if (dense) second[i] = first[i];
                    }
                }
                for (int i = 0; i < cells.size(); i++) {
                    Ref a = first[i], b = second[i];
                    float dx = rng.offset(jitter), dy = rng.offset(jitter);
                    float x = (dense ? (a.x + b.x) / 2 : a.x) + dx;
                    float y = (dense ? (a.y + b.y) / 2 : a.y) + dy;
                    if (!Float.isFinite(x) || !Float.isFinite(y)) throw new IOException("Reduce coordinate or jitter magnitudes");
                    placed.put(cells.get(i), new Placement(a, b, dx, dy, dense ? bx.clip(x) : x, dense ? by.clip(y) : y));
                }
            }
        }
        try (var result = output(dir, "projection.tsv", "cell","group","reference_1","reference_2","dx","dy","x","y")) {
            for (var e : groups.entrySet()) {
                Placement p = placed.get(e.getKey());
                result.printRecord(e.getKey(), e.getValue(), p.first.cell, p.second == null ? "" : p.second.cell,
                        p.dx, p.dy, p.x, p.y);
            }
        }
        manifest.put("profile", profile);
        manifest.put("seed", seed);
        manifest.put("rng", "NumPy PCG64");
        manifest.put("jitter", jitter);
        manifest.put("query_cells", groups.size());
        manifest.put("reference_cells", seen.size());
        warnings.add("WARNING. Randomized display only. Use the supplied groups for interpretation. Do not infer similarity from distances.");
        warnings.add(successor
                ? "WARNING. Later AltAnalyze3 behavior (7eb69f0). Review groups.tsv for trimming and two-cell placements."
                : "WARNING. Study description only. The original script and historical seed are unavailable. Check your jitter and seed.");
    }
}
