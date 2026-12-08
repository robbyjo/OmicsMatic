/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Directional, size-stratified segment overlap for human IBIS benchmarking. */
final class IbisEvaluation {
    private IbisEvaluation() {}
    private record Key(String a, String b, String chrom) {}
    private record Segment(Key key, double start, double end, long row) {
        double length() { return end - start; }
    }
    private record Hit(Segment segment, double length) {}
    private static final class Index {
        final List<Segment> values;
        final double[] maxEnd;
        Index(List<Segment> group) {
            values = group;
            group.sort(Comparator.comparingDouble(Segment::start));
            maxEnd = new double[group.size()];
            double max = Double.NEGATIVE_INFINITY;
            for (int i = 0; i < group.size(); i++) maxEnd[i] = max = Math.max(max, group.get(i).end);
        }
        Hit best(Segment q) {
            // Intervals before this bound all end at or before the query starts.
            int lo = 0, hi = maxEnd.length;
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (maxEnd[mid] <= q.start) lo = mid + 1; else hi = mid;
            }
            Segment winner = null;
            double best = 0;
            for (int i = lo; i < values.size(); i++) {
                Segment v = values.get(i);
                if (v.start >= q.end) break;
                double overlap = Math.min(q.end, v.end) - Math.max(q.start, v.start);
                if (overlap > best || overlap > 0 && overlap == best && v.row < winner.row) {
                    best = overlap;
                    winner = v;
                }
            }
            return new Hit(winner, best);
        }
    }

    private record Columns(int first, int second, int chrom, int start, int end, double scale) {}
    private static Columns header(String[] names) {
        List<String> h = List.of(names);
        if (h.containsAll(List.of("iid1", "iid2", "chromosome", "start_cm", "end_cm")))
            return new Columns(h.indexOf("iid1"), h.indexOf("iid2"), h.indexOf("chromosome"),
                    h.indexOf("start_cm"), h.indexOf("end_cm"), 1);
        if (h.containsAll(List.of("iid1", "iid2", "ch", "StartM", "EndM")))
            return new Columns(h.indexOf("iid1"), h.indexOf("iid2"), h.indexOf("ch"),
                    h.indexOf("StartM"), h.indexOf("EndM"), 100);
        return null;
    }
    /** Resolve exact names through a pedigree; a repeated bare IID needs a family identifier. */
    private static final class Names {
        final Map<String,String> labels = new HashMap<>();
        final Set<String> ambiguous = new HashSet<>();
        Names(Path fam) throws IOException {
            Set<String> fullLabels = new HashSet<>();
            try (var reader = IbdSegments.reader(fam)) {
                long row = 0;
                for (String line; (line = reader.readLine()) != null;) {
                    row++;
                    String[] v = line.strip().split("\\s+");
                    if (v.length != 6) throw new IOException("Expected six FAM fields on line " + row);
                    String full = v[0] + ":" + v[1];
                    if (!fullLabels.add(full)) throw new IOException("Ambiguous FID:IID in FAM: " + full);
                    alias(full, full);
                    alias(v[1], full);
                }
            }
            if (fullLabels.isEmpty()) throw new IOException("Empty FAM file");
        }
        private void alias(String name, String canonical) {
            String old = labels.putIfAbsent(name,canonical);
            if (old != null && !old.equals(canonical)) ambiguous.add(name);
        }
        String resolve(String name) throws IOException {
            if (ambiguous.contains(name)) throw new IOException("Ambiguous sample label " + name + " in --fam. Supply unambiguous family-qualified segment IDs");
            String canonical = labels.get(name);
            if (canonical == null) throw new IOException("Sample " + name + " is absent from --fam. Check the cohort and its IDs");
            return canonical;
        }
    }

    private static List<Segment> read(Path p, Names names) throws IOException {
        List<Segment> segments = new ArrayList<>();
        try (var r = IbdSegments.reader(p)) {
            Columns c = null;
            int width = -1;
            boolean rawSeg = false;
            long row = 0;
            for (String line; (line = r.readLine()) != null;) {
                row++;
                String[] f = line.strip().split("\\s+");
                if (c == null) {
                    width = f.length;
                    c = header(f);
                    if (c != null) {
                        if (new HashSet<>(List.of(f)).size() != f.length) throw new IOException("Duplicate header in " + p);
                        continue;
                    }
                    if (f.length != 12) throw new IOException("Expected an IBIS SEG record or a header with genetic endpoints in " + p);
                    c = new Columns(0, 1, 2, 6, 7, 1);
                    rawSeg = true;
                }
                if (f.length != width || (rawSeg &&
                        !(f[5].equals("IBD1") || f[5].equals("IBD2"))))
                    throw new IOException("Unexpected segment layout at " + p + " line " + row);
                String a = f[c.first], b = f[c.second], chrom = f[c.chrom];
                if (names != null) { a = names.resolve(a); b = names.resolve(b); }
                if (a.equals(b)) throw new IOException("Expected two distinct individuals at " + p + " line " + row);
                double start = c.scale * Double.parseDouble(f[c.start]), end = c.scale * Double.parseDouble(f[c.end]);
                if (!Double.isFinite(start) || !Double.isFinite(end) || !Double.isFinite(end-start) || start >= end)
                    throw new IOException("Invalid genetic interval at " + p + " line " + row);
                Key key = a.compareTo(b) < 0 ? new Key(a,b,chrom) : new Key(b,a,chrom);
                segments.add(new Segment(key,start,end,row));
            }
        }
        return segments;
    }

    private static Map<Key,Index> index(List<Segment> segments) {
        Map<Key,List<Segment>> groups = new HashMap<>();
        for (Segment s : segments) groups.computeIfAbsent(s.key, k -> new ArrayList<>()).add(s);
        Map<Key,Index> result = new HashMap<>();
        groups.forEach((k,v) -> result.put(k,new Index(v)));
        return result;
    }
    private static final class Counts {
        long total, matched;
        double sum, matchedSum;
        void add(double length, boolean match) {
            total++;
            sum += length;
            if (match) { matched++; matchedSum += length; }
        }
    }

    private static void score(String direction, List<Segment> queries, Map<Key,Index> targets,
            double threshold, java.io.BufferedWriter rows, java.io.BufferedWriter summary) throws IOException {
        String[] labels = {"[5,6)", "[6,8)", "[8,12)", "[12,inf)"};
        Counts[] bins = {new Counts(), new Counts(), new Counts(), new Counts()};
        for (Segment q : queries) {
            double length = q.length();
            if (length < 5) continue;
            int bin = length < 6 ? 0 : length < 8 ? 1 : length < 12 ? 2 : 3;
            Index candidates = targets.get(q.key);
            Hit hit = candidates == null ? new Hit(null, 0) : candidates.best(q);
            double fraction = hit.length / length;
            boolean match = fraction >= threshold;
            bins[bin].add(length, match);
            rows.write(String.join("\t", direction, Long.toString(q.row), q.key.a, q.key.b, q.key.chrom,
                    Double.toString(q.start), Double.toString(q.end), labels[bin],
                    hit.segment == null ? "" : Long.toString(hit.segment.row),
                    Double.toString(hit.length), Double.toString(fraction), Boolean.toString(match)));
            rows.newLine();
        }
        for (int i = 0; i < bins.length; i++) {
            Counts c = bins[i];
            summary.write(String.join("\t",direction,labels[i],Long.toString(c.total),Long.toString(c.matched),
                    c.total == 0 ? "NA" : Double.toString(c.matched/(double)c.total),
                    Double.toString(c.sum),Double.toString(c.matchedSum),
                    c.total == 0 ? "NA" : Double.toString(c.matchedSum/c.sum)));
            summary.newLine();
        }
    }

    static void write(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path truth = Path.of(required(opts,"truth")), calls = Path.of(required(opts,"calls"));
        double threshold = number(opts,"overlap",.5);
        if (!(threshold > 0 && threshold <= 1)) throw new IOException("--overlap must be in (0,1]");
        Names names = null;
        if (opts.containsKey("fam")) {
            Path fam = Path.of(required(opts,"fam"));
            names = new Names(fam);
            manifest.put("fam_sha256", hash(fam));
        }
        List<Segment> observed = read(calls,names), reference = read(truth,names);
        Map<Key,Index> observedIndex = index(observed), referenceIndex = index(reference);
        long shared = referenceIndex.keySet().stream().filter(observedIndex::containsKey).count();
        manifest.put("common_pair_chromosome_keys", shared);
        if (shared == 0 && !observed.isEmpty() && !reference.isEmpty())
            warnings.add("Zero common sample-pair and chromosome combinations between the two nonempty inputs. "
                    + "Verify chromosome labels and whether one file uses IID and the other FID:IID. "
                    + "Supply a matching --fam file to resolve both sets of labels before interpreting zero matches.");
        try (var rows = Files.newBufferedWriter(out.resolve("matches.tsv"));
             var summary = Files.newBufferedWriter(out.resolve("metrics.tsv"))) {
            rows.write("metric\tquery_line\tiid1\tiid2\tchromosome\tstart_cm\tend_cm\tbin_cm\tbest_counterpart_line\toverlap_cm\tfraction_of_query\tmatched\n");
            summary.write("metric\tbin_cm\tsegments\tmatched\tsegment_fraction\ttotal_cm\tmatched_segment_cm\tlength_weighted_fraction\n");
            score("recall",reference,observedIndex,threshold,rows,summary);
            score("precision",observed,referenceIndex,threshold,rows,summary);
        }
        manifest.put("truth_sha256",hash(truth)); manifest.put("calls_sha256",hash(calls));
        manifest.put("overlap_fraction_of_query",threshold); manifest.put("truth_segments",reference.size());
        manifest.put("called_segments",observed.size());
        if (observed.isEmpty() || reference.isEmpty())
            warnings.add("One or both segment sets are empty. A bin without query segments has an undefined denominator, reported as NA. Check the two input sets.");
    }
}
