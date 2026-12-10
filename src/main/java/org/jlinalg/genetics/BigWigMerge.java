/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.Closeable;
import java.io.IOException;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** UCSC bigWigMerge v2 semantics on indexed, local BigWig v4 inputs. */
public final class BigWigMerge {
    private static final int WINDOW = 65_536;
    private BigWigMerge() {}

    public record Settings(boolean maximum, double clip, double adjust, double threshold) {}
    public record Result(int chromosomes, long intervals) {}

    /** Merge ordered inputs into headerless bedGraph, coalescing equal raw values across windows. */
    public static Result write(List<Path> paths, Settings settings, Writer output) throws IOException {
        try (Inputs inputs = new Inputs()) {
            Map<String, Long> lengths = new LinkedHashMap<>();
            for (Path path : paths) {
                var input = new BigWigMergeInput(path);
                inputs.files.add(input);
                for (var chromosome : input.lengths.entrySet()) {
                    Long old = lengths.putIfAbsent(chromosome.getKey(), chromosome.getValue());
                    if (old != null && !old.equals(chromosome.getValue()))
                        throw new IOException("Conflicting chromosome lengths for " + chromosome.getKey() + " in "
                            + path + " (" + chromosome.getValue() + " versus " + old + "). Supply the same assembly.");
                }
            }
            var names = new ArrayList<>(lengths.keySet());
            // The original prepends each newly discovered chromosome before sorting, which breaks numeric-name ties.
            Collections.reverse(names);
            var encoded = new HashMap<String, byte[]>();
            names.forEach(name -> encoded.put(name, name.getBytes(StandardCharsets.UTF_8)));
            names.sort((a, b) -> naturalCompare(encoded.get(a), encoded.get(b)));
            long rows = 0;
            var window = new Window(settings);
            var sink = new Runs(output, settings);
            for (String chromosome : names) {
                sink.chromosome = chromosome;
                long length = lengths.get(chromosome);
                for (long start = 0; start < length; start += WINDOW) {
                    long end = Math.min(start + WINDOW, length);
                    for (var input : inputs.files) input.visit(chromosome, start, end, window);
                    window.merge(start, (int)(end - start), sink);
                }
                rows += sink.finish();
            }
            return new Result(lengths.size(), rows);
        }
    }

    private static final class Inputs implements Closeable {
        final List<BigWigMergeInput> files = new ArrayList<>();
        @Override public void close() throws IOException {
            IOException first = null;
            for (var file : files) {
                try { file.close(); }
                catch (IOException failure) {
                    if (first == null) first = failure;
                    else first.addSuppressed(failure);
                }
            }
            if (first != null) throw first;
        }
    }

    private static final class Window implements BigWigMergeInput.Visitor {
        final Settings settings;
        long[] edges = new long[512];
        double[] values = new double[256];
        int count;
        final int[] active = new int[64];
        int activeCount;
        java.util.TreeSet<Integer> crowded;

        Window(Settings settings) { this.settings = settings; }

        @Override public void interval(int start, int end, float value) {
            double clipped = value > settings.clip ? settings.clip : value;
            if (clipped == 0) return;
            if (count == values.length) {
                values = java.util.Arrays.copyOf(values, Math.multiplyExact(count, 2));
                edges = java.util.Arrays.copyOf(edges, Math.multiplyExact(values.length, 2));
            }
            values[count] = clipped;
            // Sort by coordinate, then stable file/record ordinal. The low bit identifies starts.
            long ordinal = (long)count << 1;
            edges[2 * count] = ((long)start << 32) | ordinal | 1;
            edges[2 * count + 1] = ((long)end << 32) | ordinal;
            count++;
        }

        private void change(long edge) {
            int ordinal = ((int)edge) >>> 1;
            boolean entering = (edge & 1) != 0;
            if (entering && activeCount == active.length && crowded == null) {
                crowded = new java.util.TreeSet<>();
                for (int i = 0; i < activeCount; i++) crowded.add(active[i]);
            }
            if (crowded != null) {
                if (entering) crowded.add(ordinal);
                else crowded.remove(ordinal);
                return;
            }
            int at = java.util.Arrays.binarySearch(active, 0, activeCount, ordinal);
            if (entering) {
                at = -at - 1;
                System.arraycopy(active, at, active, at + 1, activeCount - at);
                active[at] = ordinal;
                activeCount++;
            } else {
                --activeCount;
                System.arraycopy(active, at + 1, active, at, activeCount - at);
            }
        }

        // Incremental subtraction changes cancellation; fold active records in the original order.
        private double signal() {
            double result = 0;
            if (crowded == null) {
                if (settings.maximum) {
                    for (int i = 0; i < activeCount; i++) {
                        double next = values[active[i]];
                        if (next > result) result = next;
                    }
                } else {
                    for (int i = 0; i < activeCount; i++) result += values[active[i]];
                }
            } else {
                for (int id : crowded) {
                    double next = values[id];
                    if (!settings.maximum) result += next;
                    else if (next > result) result = next;
                }
            }
            return result;
        }

        void merge(long start, int width, Runs sink) throws IOException {
            int end = 2 * count;
            java.util.Arrays.sort(edges, 0, end);
            int offset = 0, i = 0;
            double merged = 0;
            while (i < end) {
                int next = (int)(edges[i] >>> 32);
                if (next > offset) sink.range(start + offset, start + next, merged);
                do {
                    change(edges[i++]);
                } while (i < end && (int)(edges[i] >>> 32) == next);
                merged = signal();
                offset = next;
            }
            if (offset < width) sink.range(start + offset, start + width, merged);
            count = 0;
            activeCount = 0;
            crowded = null;
        }
    }

    private static final class Runs {
        final Writer output;
        final Settings settings;
        String chromosome;
        long start, end, emitted;
        double value;
        final long[] numberBits = new long[4096];
        final String[] numberText = new String[4096];

        Runs(Writer output, Settings settings) {
            this.output = output;
            this.settings = settings;
        }

        void range(long a, long b, double next) throws IOException {
            if (end > start && next == value) {
                end = b;
                return;
            }
            emit();
            start = a;
            end = b;
            value = next;
        }

        void emit() throws IOException {
            double adjusted = value + settings.adjust;
            if (end <= start || !(adjusted > settings.threshold)) return;
            output.write(chromosome);
            output.write('\t');
            output.write(Long.toString(start));
            output.write('\t');
            output.write(Long.toString(end));
            output.write('\t');
            long bits = Double.doubleToRawLongBits(adjusted);
            int hash = Long.hashCode(bits);
            int slot = (hash ^ (hash >>> 12) ^ (hash >>> 22)) & (numberText.length - 1);
            if (numberText[slot] == null || numberBits[slot] != bits) {
                if (adjusted != 0 && adjusted == (int)adjusted && Math.abs(adjusted) < 1_000_000)
                    numberText[slot] = Integer.toString((int)adjusted);
                else
                    numberText[slot] = BigWigToWig.format(adjusted);
                numberBits[slot] = bits;
            }
            output.write(numberText[slot]);
            output.write('\n');
            ++emitted;
        }

        long finish() throws IOException {
            emit();
            long count = emitted;
            start = end = emitted = 0;
            return count;
        }
    }

    private static int unsigned(byte[] text, int i) { return i < text.length ? text[i] & 255 : 0; }
    private static boolean digit(int value) { return value >= '0' && value <= '9'; }

    /** Linux Kent calls atoi on each remaining string before advancing past leading digits. */
    private static int prefixInteger(byte[] text, int i) {
        while (i < text.length && (unsigned(text, i) == 32 || unsigned(text, i) >= 9 && unsigned(text, i) <= 13)) i++;
        boolean negative = unsigned(text, i) == '-';
        if (negative || unsigned(text, i) == '+') i++;
        long limit = negative ? Long.MIN_VALUE : -Long.MAX_VALUE;
        long result = 0;
        while (digit(unsigned(text, i))) {
            int d = unsigned(text, i++) - '0';
            if (result < limit / 10 || result * 10 < limit + d)
                return (int)(negative ? Long.MIN_VALUE : Long.MAX_VALUE);
            result = result * 10 - d;
        }
        return (int)(negative ? result : -result);
    }

    private static int naturalCompare(byte[] a, byte[] b) {
        int i = 0, j = 0;
        while (true) {
            int numeric = prefixInteger(a, i) - prefixInteger(b, j);
            if (numeric != 0) return numeric;
            while (digit(unsigned(a, i))) i++;
            while (digit(unsigned(b, j))) j++;
            int beginA = i, beginB = j;
            while (i < a.length && !digit(unsigned(a, i))) i++;
            while (j < b.length && !digit(unsigned(b, j))) j++;
            int lenA = i - beginA, lenB = j - beginB;
            if (lenA != lenB)
                return java.util.Arrays.compareUnsigned(a, beginA, a.length, b, beginB, b.length);
            if (lenA == 0) return 0;
            int nonNumeric = java.util.Arrays.compareUnsigned(a, beginA, i, b, beginB, j);
            if (nonNumeric != 0) return nonNumeric;
        }
    }
}
