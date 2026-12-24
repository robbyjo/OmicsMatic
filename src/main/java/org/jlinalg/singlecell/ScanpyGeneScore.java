/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.*;
import org.jlinalg.stats.NumpyPcg64;
import org.jlinalg.stats.NumpyRandomState;

/** Expression-matched control selection and per-cell Scanpy gene-set scores. */
public final class ScanpyGeneScore {
    public enum Edition { V191, V1104, V1130 }
    public record Options(Edition edition, int bins, int size, boolean ctrlAsRef, boolean generator, long seed) {
        public Options {
            Objects.requireNonNull(edition);
            if (bins < 2 || size < 1) throw new IllegalArgumentException("Require at least two bins and a positive control size");
            if (seed < 0 || seed > 0xffffffffL) throw new IllegalArgumentException("Use a uint32 seed");
            if (edition == Edition.V191 && !ctrlAsRef)
                throw new IllegalArgumentException("Scanpy 1.9.1 samples before removing targets. Use --ctrl-as-ref true");
            if (edition != Edition.V1130 && generator)
                throw new IllegalArgumentException("Use --rng legacy before Scanpy 1.13.0");
        }
    }
    public record Selection(List<String> targets, Map<String,Integer> controls, List<String> ignored,
                            List<Integer> emptyBins) {}
    public record Score(double targetMean, double controlMean, int targets, int controls) {
        public double value() { return targetMean - controlMean; }
    }

    private final Options options;
    private final Set<String> measured;
    private final Map<String,Integer> geneBin = new LinkedHashMap<>();
    private final Map<Integer,List<String>> members = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();
    private final int width;

    /** Supply means in matrix order. NaN denotes a gene with no observations. */
    public ScanpyGeneScore(Map<String,Double> means, List<String> pool, Options options) {
        this.options = options;
        measured = Set.copyOf(means.keySet());
        var order = new ArrayList<>(means.keySet());
        var genes = new LinkedHashSet<String>();
        if (pool == null) genes.addAll(order);
        else for (String name : pool) {
            if (!measured.contains(name)) warnings.add("Ignored unmeasured pool gene " + name);
            else if (!genes.add(name)) throw new IllegalArgumentException("Duplicate pool gene " + name);
        }
        if (genes.isEmpty()) throw new IllegalArgumentException("No measured genes in the pool");
        // All three releases skip subsetting a full-width pool, even when
        // its labels are permuted. Make this special case visible.
        boolean full = genes.size() == order.size();
        if (full && !order.equals(new ArrayList<>(genes)))
            warnings.add("Full-length reordered pool. Scanpy pairs matrix-order means with the supplied labels. "
                    + "Use matrix order to keep labels aligned with their own means.");
        var finite = new LinkedHashMap<String,Double>();
        int i = 0;
        for (String name : genes) {
            double x = means.get(full ? order.get(i++) : name);
            if (Double.isInfinite(x)) throw new IllegalArgumentException("Infinite mean for " + name);
            if (Double.isNaN(x)) warnings.add("Excluded gene with no observed expression from the pool: " + name);
            else finite.put(name, x == 0 ? 0.0 : x);
        }
        if (finite.isEmpty()) throw new IllegalArgumentException("No observed genes in the pool");
        double[] sorted = finite.values().stream().mapToDouble(Double::doubleValue).sorted().toArray();
        var rank = new HashMap<Double,Integer>();
        for (i = 0; i < sorted.length; i++) rank.putIfAbsent(sorted[i], i + 1);
        width = (int)Math.rint((double)sorted.length / (options.bins - 1));
        if (width == 0)
            warnings.add("Rounded expression bin width is zero. All finite genes fall in one infinite bin. "
                    + "Reduce --n-bins for a stratified comparison.");
        for (var e : finite.entrySet()) {
            int bin = width == 0 ? Integer.MAX_VALUE : rank.get(e.getValue()) / width;
            geneBin.put(e.getKey(), bin);
            members.computeIfAbsent(bin, k -> new ArrayList<>()).add(e.getKey());
        }
    }

    public List<String> warnings() { return List.copyOf(warnings); }
    public int binWidth() { return width; }
    public int poolSize() { return geneBin.size(); }
    public String binLabel(int bin) { return width == 0 ? "inf" : Integer.toString(bin); }

    /** Each signature starts a fresh seeded stream, as for separate score_genes calls. */
    public Selection select(List<String> signature) {
        var targets = new LinkedHashSet<String>();
        var ignored = new LinkedHashSet<String>();
        var cuts = new TreeSet<Integer>();
        for (String name : signature) {
            if (!measured.contains(name)) {
                ignored.add(name);
                continue;
            }
            Integer bin = geneBin.get(name);
            if (bin == null) throw new IllegalArgumentException("Measured target " + name
                    + " is outside the finite gene pool. Include it in --pool and check its values");
            targets.add(name);
            cuts.add(bin);
        }
        if (targets.isEmpty()) throw new IllegalArgumentException("No measured genes in the signature " + ignored);
        var controls = new LinkedHashMap<String,Integer>();
        var empty = new ArrayList<Integer>();
        var state = options.generator ? null : new NumpyRandomState(options.seed);
        int ordinal = 0;
        for (int cut : cuts) {
            var candidates = new ArrayList<>(members.get(cut));
            if (!options.ctrlAsRef) candidates.removeIf(targets::contains);
            int n = candidates.size(), k = Math.min(options.size, n);
            int previous = controls.size();
            if (options.generator && n > k) {
                for (int index : NumpyPcg64.child(options.seed, ordinal).sample(n, k))
                    add(controls, candidates.get(index), targets, cut);
            } else {
                // 1.9.1 consumes shuffle draws even when taking the whole bin.
                if (options.edition == Edition.V191 || n > k) shuffle(candidates, state);
                for (int j = 0; j < k; j++) add(controls, candidates.get(j), targets, cut);
            }
            if (controls.size() == previous) empty.add(cut);
            ordinal++;
        }
        if (controls.isEmpty()) throw new IllegalArgumentException("No control genes remain. Increase the pool, "
                + "reduce --n-bins or increase --ctrl-size");
        return new Selection(List.copyOf(targets), Collections.unmodifiableMap(controls),
                List.copyOf(ignored), List.copyOf(empty));
    }

    private static void add(Map<String,Integer> result, String gene, Set<String> targets, int cut) {
        if (!targets.contains(gene)) result.put(gene, cut);
    }

    private static void shuffle(List<String> names, NumpyRandomState random) {
        for (int i = names.size() - 1; i > 0; i--) {
            int mask = -1 >>> Integer.numberOfLeadingZeros(i);
            int j;
            do { j = random.nextInt() & mask; } while (j > i);
            Collections.swap(names, i, j);
        }
    }

    /** Mean over cells including implicit zeros, omitting explicit NaNs. */
    public static double mean(int cells, int[] indices, double[] values) {
        if (cells <= 0 || values.length != indices.length || values.length > cells)
            throw new IllegalArgumentException("Invalid expression dimensions");
        // Accumulate in cell order even for shuffled sparse coordinates.
        boolean ordered = true;
        for (int i = 0; i < indices.length; i++) {
            if (indices[i] < 0 || indices[i] >= cells) throw new IllegalArgumentException("Invalid cell index");
            if (i > 0 && indices[i] <= indices[i - 1]) ordered = false;
        }
        long[] keys = null;
        if (!ordered) {
            keys = new long[indices.length];
            for (int i = 0; i < indices.length; i++) keys[i] = ((long)indices[i] << 32) | i;
            Arrays.sort(keys);
        }
        int count = cells;
        double sum = 0;
        for (int i = 0; i < indices.length; i++) {
            if (!ordered && i > 0 && (keys[i] >>> 32) == (keys[i-1] >>> 32))
                throw new IllegalArgumentException("Duplicate cell for a gene");
            double x = values[ordered ? i : (int)keys[i]];
            if (Double.isNaN(x)) count--;
            else sum += x;
        }
        if (!Double.isFinite(sum)) throw new IllegalArgumentException("Nonfinite expression sum");
        return count == 0 ? Double.NaN : sum / count;
    }

    /** Visit each selected gene once. Counts start with all structural zeros included. */
    public static final class Accumulator {
        private final double[][] sum;
        private final int[][] observed;
        private final Set<String> targets, controls;

        public Accumulator(Selection selection, int cells) {
            if (cells < 1) throw new IllegalArgumentException("No cells");
            targets = new HashSet<>(selection.targets);
            controls = new HashSet<>(selection.controls.keySet());
            sum = new double[2][cells];
            observed = new int[2][cells];
            Arrays.fill(observed[0], targets.size());
            Arrays.fill(observed[1], controls.size());
        }

        public void accept(String gene, int[] cells, double[] values) {
            int group = targets.remove(gene) ? 0 : controls.remove(gene) ? 1 : -1;
            if (group == -1 || cells.length != values.length)
                throw new IllegalArgumentException("Unexpected or repeated gene " + gene);
            for (int i = 0; i < cells.length; i++) {
                if (Double.isNaN(values[i])) observed[group][cells[i]]--;
                else sum[group][cells[i]] += values[i];
            }
        }

        public Score score(int cell) {
            if (!targets.isEmpty() || !controls.isEmpty())
                throw new IllegalStateException("Missing selected expression rows");
            int a = observed[0][cell], b = observed[1][cell];
            var s = new Score(sum[0][cell] / a, sum[1][cell] / b, a, b);
            if (!Double.isFinite(s.value()))
                throw new IllegalArgumentException("Undefined score. Check missing values and numeric scale");
            return s;
        }
    }

    public static String phase(double s, double g2m) {
        if (!Double.isFinite(s) || !Double.isFinite(g2m)) throw new IllegalArgumentException("Undefined phase");
        return s < 0 && g2m < 0 ? "G1" : g2m > s ? "G2M" : "S";
    }
}
