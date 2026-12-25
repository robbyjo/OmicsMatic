/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Diploid autosomal hard-call GRM with the SAIGE 1.5.2 sampling and refinement rules. */
public final class SaigeSparseGrm {
    public record Marker(String id, float frequency, int missing, int fill, int retainedIndex,
                         boolean poolEligible) {}
    public record Summary(int retained, int pool, int draws, int omittedFirst, int omittedSecond,
                          long candidatePairs, long entries, int workers) {}
    @FunctionalInterface public interface Entry {
        /** Zero-based coordinates, in lower-triangular row order. */
        void write(int row, int column, float value) throws IOException;
    }
    private final int samples, variants, workers;
    private final double minMaf;
    private final float maxMissing;
    private final List<Marker> markers = new ArrayList<>();
    private final byte[][] calls;
    private final float[] products;
    private final long chunkBytes;
    private int retained, eligible, variable;
    private int[] draw;

    /** Keep two bits per cell. Chunk size controls concurrent output rows, not total JVM memory. */
    public SaigeSparseGrm(int samples, int variants, double minMaf, double maxMissing,
                          int threads, long chunkBytes) {
        if (samples < 2 || samples > 1_000_000 || variants < 1 || variants > 5_000_000
                || !(minMaf >= 0 && minMaf <= 0.5) || !(maxMissing >= 0 && maxMissing <= 1)
                || threads < 1 || threads > 64 || chunkBytes <= 0)
            throw new IllegalArgumentException("Invalid GRM dimensions, frequencies or resource limits");
        this.samples = samples;
        this.variants = variants;
        this.minMaf = minMaf;
        this.maxMissing = (float) maxMissing;
        this.chunkBytes = chunkBytes;
        workers = (int) Math.min(Math.min(threads, samples), Math.max(1, chunkBytes / (4L * samples)));
        int stride = (variants + 3) / 4;
        Runtime vm = Runtime.getRuntime();
        long headroom = vm.maxMemory() - (vm.totalMemory() - vm.freeMemory());
        long estimate = samples * (stride + 32L + 8L * workers) + 168L * variants;
        if (estimate > headroom * 0.80)
            throw new IllegalArgumentException("Insufficient JVM heap for packed GRM panel. Increase -Xmx or use a smaller QC panel");
        calls = new byte[samples][stride];
        products = new float[variants * 16];
    }

    /** Called in source BIM order. Missing calls are NaN, observed values are A1 counts. */
    public void add(String id, double[] dosages) {
        if (draw != null || markers.size() >= variants || dosages.length != samples)
            throw new IllegalStateException("Unexpected GRM marker or sample count");
        int ac = 0, missing = 0;
        for (double x : dosages) {
            if (Double.isNaN(x)) missing++;
            else if (x == 0 || x == 1 || x == 2) ac += (int) x;
            else throw new IllegalArgumentException("Invalid hard call at " + id);
        }
        if (missing == samples) throw new IllegalArgumentException("All genotypes missing at " + id);
        int fill = Math.round(ac / (float) (samples - missing));
        float p = (ac + missing * fill) / (2f * samples);
        // The C++ filter follows imputation. R checks the retained frequency vector
        // again in double precision when forming the sampling pool.
        boolean pass = Math.min(p, 1f - p) >= (float) minMaf && missing / (float) samples <= maxMissing;
        boolean pool = pass && (minMaf == 0 ? p > 0 && p < 1 : p >= minMaf && p <= 1 - minMaf);
        markers.add(new Marker(id, p, missing, fill, pass ? retained : -1, pool));
        if (!pass) return;
        if (pool) eligible++;
        if (p > 0 && p < 1) variable++;
        int offset = retained >>> 2, shift = 2 * (retained & 3);
        for (int s = 0; s < samples; s++) {
            int g = Double.isNaN(dosages[s]) ? fill : (int) dosages[s];
            calls[s][offset] |= (byte) (g << shift);
        }
        float sd = (float) Math.sqrt(2f * p * (1f - p));
        float inv = sd == 0 ? 0 : 1f / sd;
        for (int i = 0; i <= 2; i++)
            for (int j = 0; j <= 2; j++)
                products[16 * retained + 4 * i + j] = ((i - 2f * p) * inv) * ((j - 2f * p) * inv);
        retained++;
    }

    public List<Marker> markers() { return java.util.Collections.unmodifiableList(markers); }
    public int drawNumber(Marker marker) {
        if (draw == null) throw new IllegalStateException("Calculate the matrix before exporting marker draws");
        return marker.retainedIndex() < 0 ? 0 : draw[marker.retainedIndex()];
    }

    private int[] sample(int size) {
        if (size < 0 || size > eligible)
            throw new IllegalArgumentException("Only " + eligible + " markers available for random_markers=" + size
                    + ". Check QC, lower the requested draw count or explicitly use --pair-screen all");
        int[] pool = new int[eligible], selected = new int[size];
        int n = 0;
        for (Marker m : markers) if (m.poolEligible()) pool[n++] = m.retainedIndex();
        var rng = new MrPressoRandom(1, MrPressoRandom.Sampling.REJECTION);
        for (int i = 0; i < size; i++) {
            // sample(x, 1) interprets a singleton positive integer as the upper bound.
            if (eligible == 1) selected[i] = rng.sampleIndex(pool[0] + 1);
            else {
                int j = rng.sampleIndex(n);
                selected[i] = pool[j];
                pool[j] = pool[--n];
            }
            draw[selected[i]] = i + 1;
        }
        return selected;
    }

    private float coefficient(byte[] a, byte[] b, int[] selection) {
        float sum = 0;
        int count = selection == null ? retained : selection.length;
        for (int k = 0; k < count; k++) {
            int m = selection == null ? k : selection[k];
            int offset = m >>> 2, shift = 2 * (m & 3);
            sum += products[(m << 4) + 4 * ((a[offset] >> shift) & 3) + ((b[offset] >> shift) & 3)];
        }
        return sum / count;
    }

    private record Row(float[] values, int candidates) {}
    private Row compute(int i, float cutoff, int[] selected, int omitted) throws InterruptedException {
        float[] values = new float[i + 1];
        int candidates = 0;
        for (int j = 0; j < i; j++) {
            if (Thread.interrupted()) throw new InterruptedException("GRM calculation interrupted");
            if (j == omitted || (selected.length != 0 && coefficient(calls[i], calls[j], selected) < cutoff)) {
                values[j] = Float.NaN;
                continue;
            }
            candidates++;
            float value = coefficient(calls[i], calls[j], null);
            values[j] = value >= cutoff ? value : Float.NaN;
        }
        values[i] = coefficient(calls[i], calls[i], null);
        return new Row(values, candidates);
    }

    /**
     * A zero draw count selects exhaustive calculation. A positive count reproduces
     * the sampled screen, including its half-open final pair boundary.
     */
    public Summary write(int draws, double cutoff, long maxEntries, Entry output)
            throws IOException, InterruptedException {
        if (draw != null || markers.size() != variants || variable == 0)
            throw new IllegalStateException("Require one complete GRM panel with polymorphic markers after QC");
        if (!(cutoff >= 0 && cutoff <= 2) || maxEntries < samples)
            throw new IllegalArgumentException("Check relatedness cutoff and max_matrix_entries including every diagonal");
        draw = new int[retained];
        int[] selected = sample(draws);
        // SAIGE 1.5.2 passes choose(n,2)-1 as the exclusive endpoint.
        int first = draws == 0 ? -1 : samples / 2 - 1;
        int second = draws == 0 ? -1 : (samples % 2 == 0 ? samples / 2 : samples - 1);
        long entries = 0, candidates = 0;
        int window = (int) Math.min(2L * workers, Math.max(1, chunkBytes / (4L * samples)));
        var queue = new ArrayDeque<Future<Row>>();
        var pool = Executors.newFixedThreadPool(workers);
        try {
            int next = 0;
            for (int row = 0; row < samples; row++) {
                while (next < samples && queue.size() < window) {
                    int i = next++;
                    queue.add(pool.submit(() -> compute(i, (float) cutoff, selected, i == second ? first : -1)));
                }
                Row result = queue.remove().get();
                candidates += result.candidates;
                for (int j = 0; j <= row; j++) {
                    float value = result.values[j];
                    if (Float.isNaN(value)) continue;
                    if (++entries > maxEntries)
                        throw new IOException("Exceeded max_matrix_entries. Review the cutoff and output size");
                    output.write(row, j, value);
                }
            }
        } catch (ExecutionException e) {
            throw new IOException("GRM computation failed", e.getCause());
        } finally {
            pool.shutdownNow();
            if (!pool.awaitTermination(30, TimeUnit.SECONDS))
                throw new IOException("GRM workers did not terminate");
        }
        return new Summary(retained, eligible, draws, first, second, candidates, entries, workers);
    }
}
