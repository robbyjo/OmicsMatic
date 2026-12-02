/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.TreeMap;

/** Run-length sweep over interval endpoints, with BEDTools genomecov reporting conventions. */
public final class GenomeDepth {
    public enum Report { HIST, BG, BGA, D, DZ }
    @FunctionalInterface public interface Checkpoint { void check() throws IOException; }

    private static final int SHIFT = 10;
    private static final int PAGE = 1 << SHIFT;
    private static final MathContext SIX = new MathContext(6, RoundingMode.HALF_EVEN);
    private final LinkedHashMap<String,Long> lengths;
    private final HashSet<String> visited = new HashSet<>();
    private final TreeMap<Long,int[]> pages = new TreeMap<>();
    private final TreeMap<Integer,Long> genome = new TreeMap<>();
    private final Map<Integer,String> scaled = new HashMap<>();
    private final Report report;
    private final Writer output;
    private final Checkpoint checkpoint;
    private final float scale;
    private final int maximum;
    private String chromosome;
    private long size;
    private long coveredBases;
    private boolean finished;

    public GenomeDepth(Map<String,Long> sizes, Report report, float scale, int maximum, Writer output) {
        this(sizes, report, scale, maximum, output, () -> {
            if (Thread.currentThread().isInterrupted()) throw new IOException("Coverage output interrupted");
        });
    }

    public GenomeDepth(Map<String,Long> sizes, Report report, float scale, int maximum, Writer output, Checkpoint checkpoint) {
        this.lengths = new LinkedHashMap<>(sizes);
        if (sizes.isEmpty() || sizes.values().stream().anyMatch(n -> n <= 0))
            throw new IllegalArgumentException("A sequence dictionary with positive lengths is required");
        if (!Float.isFinite(scale) || maximum < 0) throw new IllegalArgumentException("Invalid scale or maximum depth");
        this.report = report;
        this.scale = scale;
        this.maximum = maximum;
        this.output = output;
        this.checkpoint = checkpoint;
    }

    public void chromosome(String name) throws IOException {
        if (finished) throw new IllegalStateException("Coverage was already finalized");
        if (name.equals(chromosome)) return;
        Long next = lengths.get(name);
        if (next == null) throw new IOException("Chromosome missing from the sequence dictionary: " + name);
        if (!visited.add(name)) throw new IOException("Chromosome reappeared in the input: " + name + ". Group records by chromosome before running genomecov.");
        flushChromosome();
        chromosome = name;
        size = next;
    }

    /** Add one zero-based, end-exclusive span on the current chromosome. */
    public void add(long start, long end) {
        if (finished || chromosome == null) throw new IllegalStateException("Select a chromosome before adding coverage");
        if (end < start) throw new IllegalArgumentException("Interval end precedes start");
        start = Math.max(0, start);
        end = Math.min(end, size);
        if (start >= end) return;
        change(start, 1);
        if (end < size) change(end, -1);
    }

    private void change(long coordinate, int delta) {
        int[] page = pages.computeIfAbsent(coordinate >> SHIFT, unused -> new int[PAGE]);
        int index = (int)(coordinate & (PAGE-1));
        page[index] = Math.addExact(page[index], delta);
    }

    public long finish() throws IOException {
        if (finished) throw new IllegalStateException("Coverage was already finalized");
        flushChromosome();
        for (var entry : lengths.entrySet()) {
            if (visited.contains(entry.getKey())) continue;
            chromosome = entry.getKey();
            size = entry.getValue();
            flushChromosome();
        }
        if (report == Report.HIST) {
            long total = lengths.values().stream().reduce(0L, Math::addExact);
            writeHistogram("genome", total, genome);
        }
        finished = true;
        return coveredBases;
    }

    private void flushChromosome() throws IOException {
        if (chromosome == null) return;
        var histogram = new TreeMap<Integer,Long>();
        long start = 0;
        int depth = 0;
        for (var entry : pages.entrySet()) {
            checkpoint.check();
            long offset = entry.getKey() << SHIFT;
            int[] values = entry.getValue();
            for (int i = 0; i < values.length; i++) {
                if (values[i] == 0) continue;
                emit(start, offset + i, depth, histogram);
                depth = Math.addExact(depth, values[i]);
                start = offset + i;
            }
        }
        emit(start, size, depth, histogram);
        if (report == Report.HIST) {
            writeHistogram(chromosome, size, histogram);
            histogram.forEach((k,v) -> genome.merge(k,v,Math::addExact));
        }
        pages.clear();
    }

    private void emit(long start, long end, int depth, Map<Integer,Long> histogram) throws IOException {
        if (start == end) return;
        if (depth > 0) coveredBases = Math.addExact(coveredBases, end-start);
        if (report == Report.HIST) {
            histogram.merge(Math.min(depth, maximum), end-start, Math::addExact);
        } else if (report == Report.BG || report == Report.BGA) {
            if (depth == 0 && report == Report.BG) return;
            // In 2.31.1 the -max cap is applied when the next run starts.
            // The end-of-chromosome bedGraph record uses its original depth.
            int value = end == size ? depth : Math.min(depth, maximum);
            output.write(chromosome + "\t" + start + "\t" + end + "\t" + value(value) + "\n");
        } else if (depth > 0 || report == Report.D) {
            String prefix = chromosome + "\t", suffix = "\t" + value(depth) + "\n";
            for (long coordinate = start; coordinate < end; coordinate++) {
                if ((coordinate & 65535) == 0) checkpoint.check();
                output.write(prefix);
                output.write(Long.toString(report == Report.D ? coordinate + 1 : coordinate));
                output.write(suffix);
            }
        }
    }

    private String value(int depth) {
        return scaled.computeIfAbsent(depth, k -> scale == 1f ? Long.toString((long)(float)k.intValue()) : format(k * scale));
    }

    private void writeHistogram(String name, long length, Map<Integer,Long> counts) throws IOException {
        for (var e : counts.entrySet())
            output.write(name + "\t" + e.getKey() + "\t" + e.getValue() + "\t" + length + "\t" + format((float)e.getValue() / (float)length) + "\n");
    }

    // BEDTools uses the default six significant digits of a C++ output stream.
    private static String format(float value) {
        if (!Float.isFinite(value)) throw new IllegalArgumentException("Scaled depth exceeds the finite float range");
        if (value == 0) return Float.floatToRawIntBits(value) < 0 ? "-0" : "0";
        BigDecimal n = new BigDecimal((double)value).round(SIX).stripTrailingZeros();
        int exp = n.precision() - n.scale() - 1;
        if (exp >= -4 && exp < 6) return n.toPlainString();
        return n.movePointLeft(exp).stripTrailingZeros().toPlainString() + "e" + (exp < 0 ? "-" : "+")
                + (Math.abs(exp) < 10 ? "0" : "") + Math.abs(exp);
    }
}
