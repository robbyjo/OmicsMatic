/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Source algorithm: Aiden Lab, calculate_map_resolution.sh (MIT), copyright 2015.
 * See org/jlinalg/omics/juicer16/LICENSE-Juicer.txt and SOURCE.json.
 */
package org.jlinalg.omics.contact;

import java.io.*;
import java.util.*;
import java.util.regex.Pattern;

/** Juicer 1.6 map-resolution search over complete 50 bp endpoint coverage.
 * This is a QC component, not the FASTQ pipeline, a .hic writer, or a global
 * minimum search. The source's floor thresholds and actual search path remain.
 */
public final class JuicerMapResolution {
    private JuicerMapResolution() { }
    public static final long ORIGINAL_HG19_GENOME_SIZE = 3_137_161_264L;
    public static final long MAXIMUM_EXACT_AWK_INTEGER = 9_007_199_254_740_991L;
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    public record Limits(long maximumRows, int maximumGroups, long maximumCharacters,
                         int maximumLineCharacters, int maximumEvaluations) {
        public Limits {
            if (maximumRows < 1 || maximumGroups < 1 || maximumCharacters < 1
                    || maximumLineCharacters < 1 || maximumEvaluations < 1)
                throw new IllegalArgumentException("Positive complete-input and search capacities required");
        }
    }
    public record Bin(String chromosome, long start, long contacts) { }
    public record Coverage(List<Bin> bins, long inputRows, long retainedPairs,
                           long filteredPairs, long zeroChromosomePairs, boolean duplicateRowsRetained) {
        public Coverage { bins = List.copyOf(bins); }
    }
    public record Evaluation(long binSize, long nominalGenomeBins, long threshold,
                             long qualifyingBins, boolean sourceAwkCountWouldBeEmpty) implements java.io.Serializable {
        @java.io.Serial private static final long serialVersionUID = 1L;
    }
    public record Search(long resolution, long genomeSize, List<Evaluation> evaluations) {
        public Search { evaluations = List.copyOf(evaluations); }
    }
    /** Full partial search is available even when no meaningful estimate can be admitted. */
    public static final class SearchFailure extends IOException {
        @java.io.Serial private static final long serialVersionUID = 1L;
        private final ArrayList<Evaluation> evaluations;
        public SearchFailure(String message, List<Evaluation> evaluations) {
            super(message); this.evaluations = new ArrayList<>(evaluations);
        }
        public List<Evaluation> evaluations() { return List.copyOf(evaluations); }
    }
    private record Key(String chromosome, long start) { }

    /** Literal chromosome IDs; no chr prefix changes, omitted contigs, or inferred lengths. */
    public static Map<String,Long> readChromosomeSizes(Reader input, Limits limits) throws IOException {
        var rows = new Lines(input, limits); var result = new LinkedHashMap<String,Long>();
        String row;
        while ((row = rows.next()) != null) {
            String[] fields = fields(row, 2); String name = identifier(fields[0]);
            long length = integer(fields[1], 1, Integer.MAX_VALUE);
            if (result.putIfAbsent(name, length) != null) throw new IOException("Repeated literal chromosome ID");
            if (result.size() > limits.maximumGroups()) throw new IOException("Entire reference exceeds chromosome capacity");
        }
        if (result.isEmpty()) throw new IOException("Complete nonempty chromosome-size file required");
        return Collections.unmodifiableMap(result);
    }
    public static long genomeSize(Map<String,Long> chromosomes) throws IOException {
        if (chromosomes == null || chromosomes.isEmpty()) throw new IOException("Complete reference required");
        long total = 0;
        for (var row : chromosomes.entrySet()) {
            identifier(row.getKey()); Long length = row.getValue();
            if (length == null || length < 1 || length > Integer.MAX_VALUE) throw new IOException("Invalid signed-coordinate chromosome length");
            total = exactAdd(total, length);
        }
        return total;
    }
    /** Nonempty cached coverage is a distinct input mode. Duplicate rows remain separate
     * at 50 bp, exactly as in the source; coarser evaluations aggregate them.
     */
    public static Coverage readCoverage(Reader input, Map<String,Long> chromosomes, Limits limits) throws IOException {
        genomeSize(chromosomes); var rows = new Lines(input, limits); var bins = new ArrayList<Bin>();
        var seen = new HashSet<Key>(); boolean duplicate = false; String row;
        while ((row = rows.next()) != null) {
            String[] fields = fields(row, 3); String chromosome = identifier(fields[0]);
            long start = integer(fields[1], 0, Integer.MAX_VALUE), count = integer(fields[2], 1, Integer.MAX_VALUE);
            coordinate(chromosomes, chromosome, start);
            if (start % 50 != 0) throw new IOException("Complete coverage must use original 50 bp bin starts");
            Key key = new Key(chromosome, start); if (!seen.add(key)) duplicate = true;
            if (seen.size() > limits.maximumGroups()) throw new IOException("Entire coverage exceeds group capacity");
            bins.add(new Bin(chromosome, start, count));
        }
        if (bins.isEmpty()) throw new IOException("Empty cached coverage cannot supply a meaningful map resolution");
        return new Coverage(bins, rows.count, 0, 0, 0, duplicate);
    }
    /** Source long merged_nodups format: 16 whitespace-delimited columns. Count both
     * endpoints only when both MAPQs > 0, fragment IDs differ, and neither chromosome
     * is AWK numeric zero. Equal fragment IDs are excluded even on different chromosomes.
     * Positions are divided by 50 directly; no one-based-to-zero-based repair is made.
     */
    public static Coverage fromMergedNodups(Reader input, Map<String,Long> chromosomes, Limits limits) throws IOException {
        genomeSize(chromosomes); var rows = new Lines(input, limits); var counts = new HashMap<Key,Long>();
        long kept = 0, filtered = 0, zeros = 0; String row;
        while ((row = rows.next()) != null) {
            String[] fields = fields(row, 16);
            long strand1 = integer(fields[0], 0, 16), strand2 = integer(fields[4], 0, 16);
            if ((strand1 != 0 && strand1 != 16) || (strand2 != 0 && strand2 != 16)) throw new IOException("Require original 0/16 strand columns");
            String chromosome1 = identifier(fields[1]), chromosome2 = identifier(fields[5]);
            long position1 = integer(fields[2], 0, Integer.MAX_VALUE), position2 = integer(fields[6], 0, Integer.MAX_VALUE);
            long fragment1 = integer(fields[3], 0, Integer.MAX_VALUE), fragment2 = integer(fields[7], 0, Integer.MAX_VALUE);
            long mapq1 = integer(fields[8], 0, 255), mapq2 = integer(fields[11], 0, 255);
            if (mapq1 == 0 || mapq2 == 0 || fragment1 == fragment2) { filtered++; continue; }
            if (numericZero(chromosome1) || numericZero(chromosome2)) { zeros++; continue; }
            coordinate(chromosomes, chromosome1, position1); coordinate(chromosomes, chromosome2, position2);
            increment(counts, new Key(chromosome1, position1 / 50 * 50), limits);
            increment(counts, new Key(chromosome2, position2 / 50 * 50), limits); kept++;
        }
        var bins = new ArrayList<Bin>();
        counts.forEach((key,count) -> bins.add(new Bin(key.chromosome(), key.start(), count)));
        bins.sort(Comparator.comparing(Bin::chromosome).thenComparingLong(Bin::start));
        return new Coverage(bins, rows.count, kept, filtered, zeros, false);
    }
    private static boolean numericZero(String name) {
        return NUMBER.matcher(name).matches() && Double.parseDouble(name) == 0.0;
    }
    private static void increment(Map<Key,Long> counts, Key key, Limits limits) throws IOException {
        if (!counts.containsKey(key) && counts.size() >= limits.maximumGroups()) throw new IOException("Entire endpoint population exceeds group capacity");
        long count = counts.getOrDefault(key, 0L);
        if (count >= Integer.MAX_VALUE) throw new IOException("Original 50 bp integer-count profile exceeded; no rounding or truncation");
        counts.put(key, count + 1);
    }
    /** The supplied genome size is explicit. Use ORIGINAL_HG19_GENOME_SIZE for the
     * unmodified script. A sum of other reference lengths is a native extension.
     */
    public static Search search(Coverage coverage, long genomeSize, Limits limits) throws IOException {
        Objects.requireNonNull(coverage); Objects.requireNonNull(limits);
        if (genomeSize < 50 || genomeSize > MAXIMUM_EXACT_AWK_INTEGER) throw new IOException("Explicit genome size must be between 50 and the exact AWK integer capacity");
        if (coverage.bins().isEmpty()) throw new SearchFailure("Empty source coverage; no map-resolution estimate admitted", List.of());
        if (coverage.bins().size() > limits.maximumRows()) throw new IOException("Entire coverage exceeds row capacity");
        var trace = new ArrayList<Evaluation>();
        Evaluation current = evaluate(coverage, genomeSize, 50, true, limits, trace);
        long low = 50, high = 50;
        while (current.qualifyingBins() < current.threshold()) {
            low = high; high = Math.addExact(high, 1000);
            current = evaluate(coverage, genomeSize, high, false, limits, trace);
        }
        long midpoint = midpoint(low, high);
        while (midpoint < high) {
            current = evaluate(coverage, genomeSize, midpoint, false, limits, trace);
            if (current.qualifyingBins() < current.threshold()) low = midpoint; else high = midpoint;
            midpoint = midpoint(low, high);
        }
        Evaluation finalEvaluation = null;
        for (Evaluation value : trace) if (value.binSize() == high) finalEvaluation = value;
        if (finalEvaluation == null || finalEvaluation.qualifyingBins() < finalEvaluation.threshold())
            throw new SearchFailure("Original search has no evaluated supporting endpoint", trace);
        if (finalEvaluation.threshold() == 0) throw new SearchFailure("Source floor threshold collapsed to zero; no meaningful coverage-resolution estimate admitted", trace);
        return new Search(high, genomeSize, trace);
    }
    private static long midpoint(long low, long high) { return ((high - low) / 2 + low + 49) / 50 * 50; }
    private static Evaluation evaluate(Coverage coverage, long genomeSize, long size, boolean initial,
                                       Limits limits, List<Evaluation> trace) throws IOException {
        cancelled();
        if (trace.size() >= limits.maximumEvaluations()) throw new SearchFailure("Complete original search exceeds evaluation capacity; no estimate from a prefix", trace);
        long count = 0;
        if (initial) {
            for (Bin bin : coverage.bins()) { cancelled(); validateBin(bin); if (bin.contacts() >= 1000) count++; }
        } else {
            var groups = new HashMap<Key,Long>();
            for (Bin bin : coverage.bins()) {
                cancelled(); validateBin(bin); var key = new Key(bin.chromosome(), bin.start() / size * size);
                if (!groups.containsKey(key) && groups.size() >= limits.maximumGroups()) throw new SearchFailure("Complete coarsened coverage exceeds group capacity", trace);
                groups.put(key, exactAdd(groups.getOrDefault(key, 0L), bin.contacts()));
            }
            for (long contacts : groups.values()) if (contacts >= 1000) count++;
        }
        long nominalBins = genomeSize / size, threshold = nominalBins * 4 / 5;
        boolean empty = !initial && count == 0;
        var value = new Evaluation(size, nominalBins, threshold, count, empty); trace.add(value);
        if (empty) throw new SearchFailure("Original AWK count is empty; Bash numeric tests would report an error. Estimate withheld rather than treating the empty value as zero", trace);
        return value;
    }
    private static void validateBin(Bin bin) throws IOException {
        identifier(bin.chromosome());
        if (bin.start() < 0 || bin.start() > Integer.MAX_VALUE || bin.start() % 50 != 0 || bin.contacts() < 1 || bin.contacts() > Integer.MAX_VALUE)
            throw new IOException("Outside the complete original 50 bp coverage profile");
    }
    private static long exactAdd(long first, long second) throws IOException {
        if (second < 0 || first > MAXIMUM_EXACT_AWK_INTEGER - second) throw new IOException("Exact AWK integer capacity exceeded; no rounded result");
        return first + second;
    }
    private static void coordinate(Map<String,Long> references, String chromosome, long position) throws IOException {
        Long length = references.get(chromosome);
        if (length == null || position > length) throw new IOException("Unknown chromosome or coordinate outside complete reference: " + chromosome);
    }
    private static String identifier(String value) throws IOException {
        if (value == null || value.isEmpty()) throw new IOException("Literal nonempty identifier required");
        for (int i = 0; i < value.length(); i++) if (value.charAt(i) < 33 || value.charAt(i) > 126) throw new IOException("Require literal printable ASCII source identifiers");
        return value;
    }
    private static long integer(String value, long minimum, long maximum) throws IOException {
        if (value.isEmpty()) throw new IOException("Require unsigned integer source coordinates/counts");
        long number = 0;
        for (int i = 0; i < value.length(); i++) {
            int digit = value.charAt(i) - '0';
            if (digit < 0 || digit > 9) throw new IOException("Require unsigned integer source coordinates/counts");
            if (number > (maximum - digit) / 10 || digit > maximum) throw new IOException("Source integer outside declared complete profile");
            number = number * 10 + digit;
        }
        if (number < minimum) throw new IOException("Source integer outside declared complete profile");
        return number;
    }
    private static String[] fields(String row, int count) throws IOException {
        if (row.isBlank()) throw new IOException("Blank source rows are not silently ignored");
        String[] fields = row.strip().split("[ \\t]+", -1);
        if (fields.length != count) throw new IOException("Require exactly " + count + " complete source fields");
        return fields;
    }
    private static void cancelled() {
        if (Thread.currentThread().isInterrupted()) throw new java.util.concurrent.CancellationException("Juicer map-resolution search interrupted; no complete estimate");
    }
    private static final class Lines {
        final BufferedReader input; final Limits limits; long count, characters;
        Lines(Reader input, Limits limits) { this.input = input instanceof BufferedReader b ? b : new BufferedReader(input); this.limits = limits; }
        String next() throws IOException {
            cancelled(); var line = new StringBuilder(); int ch;
            while ((ch = input.read()) != -1) {
                if (++characters > limits.maximumCharacters()) throw new IOException("Complete decoded-input character capacity exceeded");
                if (ch == '\r' || ch == '\n') {
                    if (ch == '\r') { input.mark(1); int next = input.read(); if (next == '\n') { if (++characters > limits.maximumCharacters()) throw new IOException("Complete character capacity exceeded"); } else if (next != -1) input.reset(); }
                    if (++count > limits.maximumRows()) throw new IOException("Complete source row capacity exceeded");
                    return line.toString();
                }
                if (line.length() >= limits.maximumLineCharacters()) throw new IOException("Complete source line capacity exceeded");
                line.append((char)ch);
            }
            if (line.isEmpty()) return null;
            if (++count > limits.maximumRows()) throw new IOException("Complete source row capacity exceeded");
            return line.toString();
        }
    }
}
