/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Cohort statistics from hapROH 0.70 combine_ROH_df with configurable study length classes. */
final class HaprohCohort {
    private HaprohCohort() {}
    private static final CSVFormat TSV = HaprohSegments.CSV.builder().setDelimiter('\t').get();

    record Sample(String iid, String pop, Long covered, List<HaprohSegments.Block> blocks, Set<String> chromosomes) {}
    record Stats(Sample sample, double maximumM, double[] sumsM, long[] counts) {}

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest) throws IOException {
        Path roster = Path.of(FollowupSupport.required(options, "manifest")).toAbsolutePath().normalize();
        double[] cutoffs = Arrays.stream(options.getOrDefault("cutoffs-cm", "4,8,12,20").split(",", -1))
                .mapToDouble(s -> FollowupSupport.finite(s.strip(), "cutoffs-cm")).toArray();
        for (int i=0; i<cutoffs.length; i++)
            if (cutoffs[i] < 0 || (i>0 && cutoffs[i] <= cutoffs[i-1]))
                throw new IllegalArgumentException("Length cutoffs must be nonnegative and strictly increasing");
        double density = HaprohSegments.cmOption(options, "min-snps-per-cm", 100);
        double gap = HaprohSegments.cmOption(options, "max-gap-cm", .5)/100;
        double shortM = HaprohSegments.cmOption(options, "min-short-cm", 2)/100;
        double longM = HaprohSegments.cmOption(options, "min-long-cm", 4)/100;
        Roster data = load(roster, manifest);
        var samples = data.samples();
        var combined = new ArrayList<HaprohSegments.Block>();
        var stats = new ArrayList<Stats>();
        for (Sample sample : samples.values()) {
            combined.addAll(sample.blocks());
            List<HaprohSegments.Block> blocks = gap > 0
                    ? HaprohSegments.merge(sample.blocks(), gap, shortM, longM, false) : sample.blocks();
            stats.add(summarize(sample, blocks, cutoffs, density));
        }
        HaprohSegments.write(dir.resolve("roh_full.csv"), new HaprohSegments.Call(combined, data.includeBp()));
        stats.sort(Comparator.comparingDouble((Stats s) -> s.sumsM()[0]).reversed());
        writeTables(dir, stats, cutoffs);
        if (FollowupSupport.bool(options,"plot",false)) HaprohExpectations.plot(dir, stats, cutoffs);
        if (data.coverage()) writeCoverage(dir, samples.values());
        manifest.put("n_samples", samples.size());
        manifest.put("input_intervals", combined.size());
    }

    record Roster(Map<String,Sample> samples, boolean includeBp, boolean coverage) {}
    static Roster load(Path roster, Map<String,Object> manifest) throws IOException {
        var samples = new LinkedHashMap<String,Sample>();
        var hashes = new LinkedHashMap<String,String>();
        var paths = new HashSet<Path>();
        boolean includeBp = false;
        boolean coverage;
        try (var reader = FollowupSupport.textReader(roster); var table = headers(TSV).parse(reader)) {
            require(table.getHeaderNames(), List.of("iid","pop","path"), roster);
            coverage = table.getHeaderNames().contains("covered_snps");
            for (var row : table) {
                String iid = value(row, "iid"), pop = value(row, "pop"), relative = value(row, "path");
                Long covered = coverage ? exactLong(value(row, "covered_snps")) : null;
                if (covered != null && covered < 0) throw new IllegalArgumentException("covered_snps must be nonnegative");
                Sample sample = samples.computeIfAbsent(iid, key -> new Sample(iid, pop, covered, new ArrayList<>(), new HashSet<>()));
                if (!sample.pop().equals(pop) || !Objects.equals(sample.covered(), covered))
                    throw new IllegalArgumentException("Conflicting metadata for sample " + iid);
                Path file = roster.getParent().resolve(relative).normalize().toRealPath();
                if (!paths.add(file)) throw new IllegalArgumentException("Duplicate input segment path " + relative);
                includeBp |= read(sample, file);
                hashes.put(relative, FollowupSupport.hash(file));
            }
        }
        if (samples.isEmpty()) throw new IllegalArgumentException("Manifest contains no samples");
        manifest.put("manifest_sha256", FollowupSupport.hash(roster));
        manifest.put("segment_input_sha256", hashes);
        return new Roster(samples, includeBp, coverage);
    }

    private static CSVFormat headers(CSVFormat format) {
        return format.builder().setHeader().setSkipHeaderRecord(true).get();
    }
    private static void require(List<String> actual, List<String> expected, Path path) {
        if (!actual.containsAll(expected) || new HashSet<>(actual).size() != actual.size())
            throw new IllegalArgumentException(path + " requires unique headers including " + expected);
    }
    private static String value(CSVRecord row, String key) {
        String s = row.get(key);
        if (s.isBlank()) throw new IllegalArgumentException("Missing " + key + " on data row " + row.getRecordNumber());
        return s;
    }
    private static long exactLong(String s) { return new BigDecimal(s.strip()).longValueExact(); }

    private static boolean read(Sample sample, Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path); var table = headers(HaprohSegments.CSV).parse(reader)) {
            var fields = table.getHeaderNames();
            require(fields, HaprohSegments.HEADER, path);
            boolean bp = fields.contains(HaprohSegments.START_BP);
            if (bp != fields.contains(HaprohSegments.END_BP)) throw new IllegalArgumentException("Incomplete physical coordinates in " + path);
            String current = null;
            long previousStart = -1;
            for (CSVRecord row : table) {
                String iid = value(row, "iid"), ch = value(row, "ch");
                if (!sample.iid().equals(iid)) throw new IllegalArgumentException("Unexpected sample in " + path);
                if (!ch.equals(current)) {
                    if (!sample.chromosomes().add(ch))
                        throw new IllegalArgumentException("Repeat chromosome group for sample " + iid + " in " + path);
                    current = ch;
                    previousStart = -1;
                }
                long start = exactLong(value(row, "Start")), end = exactLong(value(row, "End"));
                long length = exactLong(value(row, "length"));
                double startM = FollowupSupport.finite(value(row, "StartM"), "StartM");
                double endM = FollowupSupport.finite(value(row, "EndM"), "EndM");
                double lengthM = FollowupSupport.finite(value(row, "lengthM"), "lengthM");
                if (start < 0 || start < previousStart || end <= start || length <= 0 || endM < startM || lengthM < 0)
                    throw new IllegalArgumentException("Invalid or unordered marker interval in " + path);
                previousStart = start;
                Long left = bp && !row.get(HaprohSegments.START_BP).isBlank() ? exactLong(row.get(HaprohSegments.START_BP)) : null;
                Long right = bp && !row.get(HaprohSegments.END_BP).isBlank() ? exactLong(row.get(HaprohSegments.END_BP)) : null;
                if ((left == null) != (right == null) || (left != null && (left < 0 || right < left)))
                    throw new IllegalArgumentException("Invalid physical endpoints in " + path);
                sample.blocks().add(new HaprohSegments.Block(start,end,startM,endM,length,lengthM,iid,ch,left,right));
            }
            return bp;
        }
    }

    static Stats summarize(Sample sample, List<HaprohSegments.Block> blocks, double[] cutoffs, double density) {
        long[] counts = new long[cutoffs.length];
        double[] sums = new double[cutoffs.length];
        double maximum = 0;
        for (var b : blocks) {
            double cm = b.lengthM() * 100;
            if (cm <= cutoffs[0] || !(b.length()/cm > density)) continue;
            maximum = Math.max(maximum, b.lengthM());
            for (int k=0; k<cutoffs.length && cm>cutoffs[k]; k++) {
                counts[k]++;
                sums[k] += b.lengthM();
            }
        }
        return new Stats(sample, maximum, sums, counts);
    }

    private static String label(double x) { return BigDecimal.valueOf(x).stripTrailingZeros().toPlainString(); }

    private static void writeTables(Path dir, List<Stats> stats, double[] cutoffs) throws IOException {
        var header = new ArrayList<>(List.of("max_roh","iid","pop"));
        var popHeader = new ArrayList<>(List.of("pop","n_samples"));
        for (double cutoff : cutoffs) {
            String sum = "sum_roh>" + label(cutoff);
            header.add(sum);
            header.add("n_roh>" + label(cutoff));
            popHeader.add("mean_" + sum);
        }
        var populations = new LinkedHashMap<String,List<Stats>>();
        try (var summary = HaprohSegments.records(dir.resolve("summary.csv"), HaprohSegments.CSV);
             var bins = HaprohSegments.records(dir.resolve("length-bins.tsv"), TSV)) {
            summary.printRecord(header);
            bins.printRecord("iid","pop","lower_exclusive_cM","upper_inclusive_cM","n_roh","sum_roh_cM");
            for (Stats s : stats) {
                var row = new ArrayList<Object>(List.of(s.maximumM()*100,s.sample().iid(),s.sample().pop()));
                for (int k=0; k<cutoffs.length; k++) {
                    row.add(s.sumsM()[k]*100);
                    row.add(s.counts()[k]);
                    boolean last = k+1 == cutoffs.length;
                    bins.printRecord(s.sample().iid(), s.sample().pop(), label(cutoffs[k]),
                            last ? "" : label(cutoffs[k+1]), s.counts()[k]-(last ? 0 : s.counts()[k+1]),
                            (s.sumsM()[k]-(last ? 0 : s.sumsM()[k+1]))*100);
                }
                summary.printRecord(row);
                populations.computeIfAbsent(s.sample().pop(), key -> new ArrayList<>()).add(s);
            }
        }
        try (var table = HaprohSegments.records(dir.resolve("population-summary.tsv"), TSV)) {
            table.printRecord(popHeader);
            for (var entry : populations.entrySet()) {
                var group = entry.getValue();
                var row = new ArrayList<Object>(List.of(entry.getKey(),group.size()));
                for (int k=0; k<cutoffs.length; k++) {
                    int index = k;
                    row.add(group.stream().mapToDouble(s -> s.sumsM()[index]*100).average().orElseThrow());
                }
                table.printRecord(row);
            }
        }
    }

    private static void writeCoverage(Path dir, Iterable<Sample> samples) throws IOException {
        try (var table = HaprohSegments.records(dir.resolve("p071-coverage.tsv"), TSV)) {
            table.printRecord("iid","pop","covered_snps","p071_confidence");
            for (var sample : samples) {
                long count = sample.covered();
                String category = count < 29000 ? "below study inclusion" : count > 400000 ? "high" : "low";
                table.printRecord(sample.iid(),sample.pop(),count,category);
            }
        }
    }
}
