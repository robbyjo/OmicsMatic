/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.HomLofSampling.Moment;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.HomLofSampling.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Discovery curves and matched comparisons of precomputed person-by-gene carrier counts. */
final class HomLofDiscovery {
    private HomLofDiscovery() {}
    private static final int[] THRESHOLDS = {1, 2, 10};
    private record Pool(int n, int[] counts, int[][] rows, String[] groups) {}
    private record Target(String name, int size, int observed) {}

    static void run(Pin pin, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String profile = FollowupSupport.required(opts, "profile");
        var targets = new LinkedHashMap<String,Target>();
        int step = positive(opts.getOrDefault("step", "100"), "--step");
        Pool pool;
        switch (profile) {
            case "r044" -> {
                reject(opts, "population", "targets");
                var data = HomLofR044.read(pin, dir, manifest, warnings);
                pool = aggregate(data.population(), data.carriers().values());
                data.sizes().forEach((k, n) -> targets.put(k, new Target(k, n, data.observed().get(k))));
                warnings.add("R044 uses precomputed carrier counts in S7 and presence flags in S8. "
                        + "PGR and gnomAD used different individual-level quality filters. "
                        + "Treat matched counts as descriptive and check cohort definitions before interpretation.");
            }
            case "counts" -> {
                int n = positive(FollowupSupport.required(opts, "population"), "--population");
                var counts = new HashMap<String,Integer>();
                try (var table = open(pin.path(), "gene", "carriers")) {
                    for (var row : table) {
                        String gene = field(row, "gene");
                        int c = nonnegative(field(row, "carriers"), "carriers");
                        if (c > n || counts.putIfAbsent(gene, c) != null)
                            throw new IOException("Use unique genes with 0 to " + n + " carriers. Check row " + row.getRecordNumber());
                    }
                }
                if (counts.isEmpty()) throw new IOException("Supply at least one gene with a carrier count");
                pool = aggregate(n, counts.values());
            }
            case "participants" -> {
                reject(opts, "population");
                var pairs = input(opts, "carriers");
                pool = participants(pin, pairs);
                pairs.check();
                manifest.put("carriers_sha256", pairs.sha256());
            }
            default -> throw new IOException("Choose --profile r044, counts or participants");
        }
        if (opts.containsKey("targets")) {
            var ext = input(opts, "targets");
            try (var table = open(ext.path(), "population", "participants", "observed")) {
                for (var row : table) {
                    String name = field(row, "population");
                    var t = new Target(name, positive(field(row, "participants"), "participants"),
                            nonnegative(field(row, "observed"), "observed"));
                    if (targets.putIfAbsent(name, t) != null)
                        throw new IOException("Duplicate target population at row " + row.getRecordNumber());
                }
            }
            if (targets.isEmpty()) throw new IOException("Supply at least one target or omit --targets");
            ext.check();
            manifest.put("targets_sha256", ext.sha256());
        }
        boolean compare = false;
        int reps = 0, matches = 0;
        long seed = 1;
        if (pool.rows == null) {
            reject(opts, "carriers", "seed", "replicates", "match-replicates", "compare-groups");
            warnings.add("Counts alone do not identify which genes occur together in participants. "
                    + "Use expected for the exact mean. To estimate sampling SD, supply --profile participants "
                    + "with a complete roster including noncarriers and a unique --carriers table.");
        } else {
            compare = switch (opts.getOrDefault("compare-groups", "false")) {
                case "false" -> false;
                case "true" -> true;
                default -> throw new IOException("Use --compare-groups true or false");
            };
            if (!compare && targets.isEmpty()) reject(opts, "match-replicates");
            try { seed = Long.parseLong(opts.getOrDefault("seed", "1")); }
            catch (NumberFormatException e) { throw new IOException("Use an integer --seed in the signed 64-bit range"); }
            reps = positive(opts.getOrDefault("replicates", "25"), "--replicates");
            matches = positive(opts.getOrDefault("match-replicates", "10000"), "--match-replicates");
            if (reps < 2 || matches < 2) throw new IOException("Use at least two replicates for sample SD");
            manifest.put("seed", seed);
            manifest.put("sampling", "SplittableRandom, uniform Fisher-Yates prefixes without replacement, sample SD");
            manifest.put("compare_groups", compare);
        }
        manifest.put("profile", profile);
        manifest.put("population", pool.n);
        manifest.put("genes_with_carriers", Arrays.stream(pool.counts).filter(c -> c > 0).count());
        manifest.put("step", step);
        manifest.put("expectation", "Sum of Pr(Hypergeometric(N,carriers,draw) >= threshold) over genes");
        var random = new SplittableRandom(seed);
        int[] sizes = grid(pool.n, step);
        var hist = histogram(pool.counts);
        var curve = reps == 0 ? null : simulate(pool.rows, pool.counts.length, sizes, THRESHOLDS, reps, random.split());
        try (var out = output(dir, "curve.tsv", "sample_size", "threshold", "expected", "mean", "sd", "replicates")) {
            for (int i = 0; i < sizes.length; i++) {
                for (int j = 0; j < THRESHOLDS.length; j++) {
                    int k = THRESHOLDS[j];
                    Moment m = curve == null ? null : curve[i][j];
                    out.printRecord(sizes[i], k, expected(pool.n, sizes[i], k, hist),
                            m == null ? "NA" : m.mean(), m == null ? "NA" : m.sd(), reps);
                }
            }
        }
        if (!targets.isEmpty() || compare) {
            try (var out = output(dir, "comparisons.tsv", "population", "available", "participants", "observed",
                    "expected", "mean", "sd", "replicates", "status", "reference")) {
                match(out, pool, targets.values(), "all", matches, random.split(), warnings);
                if (compare) groups(out, pool, targets.keySet(), matches, random.split(), warnings);
            }
        }
    }

    private static Pool aggregate(int n, Collection<Integer> values) {
        return new Pool(n, values.stream().mapToInt(Integer::intValue).toArray(), null, null);
    }

    private static int nonnegative(String text, String name) throws IOException {
        try {
            int n = Integer.parseInt(text);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Use a nonnegative integer for " + name);
    }

    private static void reject(Map<String,String> opts, String... names) throws IOException {
        for (String key : names) if (opts.containsKey(key))
            throw new IOException("Remove --" + key + " or choose a profile and comparison that uses it");
    }

    private static Pool participants(Pin roster, Pin pairs) throws IOException {
        var people = new HashMap<String,Integer>();
        var groups = new ArrayList<String>();
        try (var table = open(roster.path(), "sample", "group")) {
            for (var row : table) {
                if (people.putIfAbsent(field(row, "sample"), groups.size()) != null)
                    throw new IOException("Duplicate roster sample at row " + row.getRecordNumber());
                groups.add(field(row, "group"));
            }
        }
        if (people.isEmpty()) throw new IOException("Supply a complete, nonempty roster including noncarriers");
        var genes = new HashMap<String,Integer>();
        var assignments = new HashMap<Integer,Set<Integer>>();
        try (var table = open(pairs.path(), "sample", "gene")) {
            for (var row : table) {
                Integer person = people.get(field(row, "sample"));
                if (person == null) throw new IOException("Unknown sample at carrier row " + row.getRecordNumber());
                int gene = genes.computeIfAbsent(field(row, "gene"), key -> genes.size());
                if (!assignments.computeIfAbsent(person, key -> new HashSet<>()).add(gene))
                    throw new IOException("Duplicate sample and gene at carrier row " + row.getRecordNumber());
            }
        }
        int[] counts = new int[genes.size()];
        int[][] rows = new int[groups.size()][];
        Arrays.fill(rows, new int[0]);
        assignments.forEach((person, indexes) -> {
            rows[person] = indexes.stream().mapToInt(Integer::intValue).toArray();
            for (int gene : rows[person]) counts[gene]++;
        });
        return new Pool(groups.size(), counts, rows, groups.toArray(String[]::new));
    }

    private static void groups(TableWriter out, Pool pool, Set<String> external, int reps,
                               SplittableRandom random, List<String> warnings) throws IOException {
        var names = new LinkedHashMap<String,Integer>();
        for (String g : pool.groups) names.merge(g, 1, Integer::sum);
        for (var entry : names.entrySet()) {
            String name = entry.getKey();
            if (external.contains(name)) throw new IOException("Use distinct target and roster group names");
            int size = entry.getValue();
            int[][] other = new int[pool.n - size][];
            int[] counts = pool.counts.clone();
            int used = 0;
            for (int i = 0; i < pool.n; i++) {
                if (pool.groups[i].equals(name)) {
                    for (int gene : pool.rows[i]) counts[gene]--;
                } else other[used++] = pool.rows[i];
            }
            int observed = 0;
            for (int i = 0; i < counts.length; i++) if (counts[i] < pool.counts[i]) observed++;
            var target = new Target(name, size, observed);
            match(out, new Pool(other.length, counts, other, null), List.of(target),
                    "other_groups", reps, random.split(), warnings);
        }
    }

    private static void match(TableWriter out, Pool pool, Collection<Target> targets, String reference,
                              int reps, SplittableRandom random, List<String> warnings) throws IOException {
        if (targets.isEmpty()) return;
        var hist = histogram(pool.counts);
        int[] sizes = targets.stream().mapToInt(Target::size).filter(n -> n <= pool.n).distinct().sorted().toArray();
        var stats = reps == 0 || sizes.length == 0 ? null
                : simulate(pool.rows, pool.counts.length, sizes, new int[]{1}, reps, random);
        for (Target t : targets) {
            if (t.size > pool.n) {
                out.printRecord(t.name, pool.n, t.size, t.observed, "NA", "NA", "NA", 0, "TOO_LARGE", reference);
                warnings.add("TOO_LARGE. Skipped " + t.name + " (" + t.size + " requested, " + pool.n
                        + " available). Use a larger reference pool to sample without replacement.");
                continue;
            }
            Moment m = stats == null ? null : stats[Arrays.binarySearch(sizes, t.size)][0];
            out.printRecord(t.name, pool.n, t.size, t.observed, expected(pool.n, t.size, 1, hist),
                    m == null ? "NA" : m.mean(), m == null ? "NA" : m.sd(), reps, "OK", reference);
        }
    }
}
