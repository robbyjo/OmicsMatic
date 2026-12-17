/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.GenomicIntervals;
import org.jlinalg.genetics.GenomicIntervals.Interval;
import org.jlinalg.sequence.PafAlignments;
import org.jlinalg.sequence.PafAlignments.Alignment;

/** Project target intervals through precomputed PAF coordinates without expanding the alignment. */
final class RustybamLiftover {
    private RustybamLiftover() {}
    private static final Pattern CIGAR_RUN = Pattern.compile("([1-9][0-9]*)([M=XID])");
    private static final Pattern NAME = Pattern.compile("[^\\p{Z}\\p{Cc}]+");

    private static final class Request {
        final Interval region;
        final String name;
        long overlaps, mappings;
        boolean partial, shifted;

        Request(String[] f, int row) {
            if (f.length < 3 || f.length > 4) throw new IllegalArgumentException("Expected BED3 or BED4");
            region = new Interval(f[0], number(f[1]), number(f[2]), Integer.toString(row), ".");
            name = f.length == 4 ? f[3] : f[0]+":"+(region.start()+1)+"-"+region.end();
            checkName(name);
            checkName(f[0]);
        }

        String status() {
            if (overlaps == 0) return "UNMAPPED";
            if (mappings == 0) return shifted ? "BOUNDARY_SKIPPED" : "GAP_ONLY";
            if (mappings > 1) return "MULTIPLE";
            return partial ? "PARTIAL" : "MAPPED";
        }
    }

    private static long number(String field) {
        if (field.isEmpty() || !field.chars().allMatch(c -> c >= '0' && c <= '9'))
            throw new IllegalArgumentException("Expected an unsigned decimal integer");
        return Long.parseLong(field);
    }

    private static void checkName(String name) {
        if (!NAME.matcher(name).matches() || name.equals("*"))
            throw new IllegalArgumentException("Expected a nonempty identifier without whitespace or controls");
    }

    private static List<Request> readBed(Path file) throws IOException {
        var requests = new ArrayList<Request>();
        long line = 0;
        try (var in = FollowupSupport.textReader(file)) {
            for (String s; (s = in.readLine()) != null;) {
                line++;
                if (s.isBlank() || s.startsWith("#")) continue;
                requests.add(new Request(s.split("\t", -1), requests.size()+1));
            }
        } catch (IllegalArgumentException ex) {
            throw new IOException("BED line "+line+". "+ex.getMessage(), ex);
        }
        if (requests.isEmpty()) throw new IOException("No BED requests");
        return requests;
    }

    private static void length(Map<String,Long> sizes, String name, String value) throws IOException {
        checkName(name);
        long n = number(value);
        Long prior = sizes.putIfAbsent(name, n);
        if (prior != null && n != prior) throw new IOException("Conflicting lengths for "+name);
    }

    // Offsets increase in alignment order. Only the final query endpoints depend on strand.
    private record Run(long target, long queryOffset, long column, long size, char op) {
        boolean paired() { return op != 'I' && op != 'D'; }
        long end() { return target + (op == 'I' ? 0 : size); }
    }

    private static List<Run> runs(Alignment a) throws IOException {
        var list = new ArrayList<Run>();
        long t = a.targetStart(), q = 0, column = 0;
        var matcher = CIGAR_RUN.matcher(a.cigar());
        int i = 0;
        while (i < a.cigar().length()) {
            if (!matcher.region(i, a.cigar().length()).lookingAt())
                throw new IOException("Use positive M, =, X, I or D runs");
            int n = Integer.parseInt(matcher.group(1));
            char op = matcher.group(2).charAt(0);
            var run = new Run(t, q, column, n, op);
            column += n;
            list.add(run);
            t = run.end();
            if (op != 'D') q += n;
            i = matcher.end();
        }
        if (list.isEmpty() || !list.get(0).paired() || !list.get(list.size()-1).paired())
            throw new IOException("Terminal insertion or deletion outside this profile");
        return list;
    }

    private record Projection(long start, long end, long qStart, long qEnd, long paired, long block, String cigar) {}

    // The pinned 0.1.29 Linux executable binary-searches expanded target positions.
    // An insertion repeats the preceding position. The first equal midpoint can be
    // inside the insertion, causing the upstream rightward scan to skip that base.
    // Find that midpoint using only the corresponding range of alignment offsets.
    private static boolean startsInsideInsertion(Alignment a, List<Run> runs, int i, Interval b) {
        if (i+1 == runs.size() || runs.get(i+1).op() != 'I') return false;
        var run = runs.get(i);
        long start = Math.max(a.targetStart(), b.start());
        if (!run.paired() || start != run.end()-1) return false;
        if (a.targetStart() > b.start() && a.targetEnd() < b.end()) return false;
        long first = run.column()+run.size()-1;
        long last = first;
        for (int j = i+1; j < runs.size() && runs.get(j).op() == 'I'; j++)
            last += runs.get(j).size();
        long left = 0, right = a.blockLength();
        while (left < right) {
            long m = left + (right-left)/2;
            if (m < first) left = m+1;
            else if (m > last) right = m;
            else return m != first;
        }
        throw new IllegalStateException("Insertion outside validated alignment");
    }

    private static Projection project(Alignment a, List<Run> runs, Request request) {
        Interval interval = request.region;
        // Find the first run extending past the BED start, then move inward over boundary gaps.
        int lo = 0, hi = runs.size();
        while (lo < hi) {
            int mid = (lo+hi) >>> 1;
            if (runs.get(mid).end() <= interval.start()) lo = mid+1;
            else hi = mid;
        }
        if (lo < runs.size() && startsInsideInsertion(a, runs, lo, interval)) {
            request.shifted = true;
            lo++;
        }
        while (lo < runs.size() && !runs.get(lo).paired()) lo++;
        if (lo == runs.size() || runs.get(lo).target() >= interval.end()) return null;
        int last = lo;
        for (int i = lo+1; i < runs.size() && runs.get(i).target() < interval.end(); i++)
            if (runs.get(i).paired()) last = i;

        var left = runs.get(lo);
        var right = runs.get(last);
        long start = Math.max(interval.start(), left.target());
        long end = Math.min(interval.end(), right.end());
        long from = left.queryOffset() + (start-left.target());
        long to = right.queryOffset() + (end-right.target());
        boolean rev = a.strand().equals("-");
        long qs = rev ? a.queryEnd()-to : a.queryStart()+from;
        long qe = rev ? a.queryEnd()-from : a.queryStart()+to;

        long paired = 0, block = 0, count = 0;
        char op = left.op();
        var cigar = new StringBuilder();
        for (int i = lo; i <= last; i++) {
            var run = runs.get(i);
            long n = run.size();
            if (i == lo) n -= start-left.target();
            if (i == last) n -= right.end()-end;
            if (run.paired()) paired += n;
            block += n;
            if (op != run.op()) {
                cigar.append(count).append(op);
                count = 0;
                op = run.op();
            }
            count += n;
        }
        return new Projection(start, end, qs, qe, paired, block, cigar.append(count).append(op).toString());
    }

    private static void write(Writer out, Object... fields) throws IOException {
        for (int i = 0; i < fields.length; i++) {
            if (i != 0) out.write('\t');
            out.write(fields[i].toString());
        }
        out.write('\n');
    }

    static long process(Path bed, Path paf, Path output, List<String> warnings) throws IOException {
        var requests = readBed(bed);
        var index = new GenomicIntervals.Index(requests.stream().map(r -> r.region).toList());
        var queries = new HashMap<String,Long>();
        var targets = new HashMap<String,Long>();
        long line = 0, row = 0, total = 0;
        try (var in = FollowupSupport.textReader(paf);
             var out = Files.newBufferedWriter(output.resolve("mappings.tsv"))) {
            out.write("bed_row\tid\tpaf_row\tquery\tquery_length\tquery_start\tquery_end\tstrand\ttarget\t"
                    +"target_length\ttarget_start\ttarget_end\taligned_pairs\tblock_length\tmapq\tcigar\n");
            for (String s; (s = in.readLine()) != null;) {
                line++;
                if (s.isBlank() || s.startsWith("#")) continue;
                row++;
                Alignment a;
                List<Run> segments;
                try {
                    var f = s.split("\t", 13);
                    if (f.length < 13) throw new IOException("Provide all PAF fields and a cg:Z: tag");
                    length(queries, f[0], f[1]);
                    length(targets, f[5], f[6]);
                    a = PafAlignments.parse(s, queries, targets, true);
                    segments = runs(a);
                } catch (IOException | IllegalArgumentException | IndexOutOfBoundsException ex) {
                    throw new IOException("PAF line "+line+". "+ex.getMessage(), ex);
                }
                var extent = new Interval(a.target(), a.targetStart(), a.targetEnd(), a.query(), a.strand());
                var hits = index.overlaps(extent, false).stream().mapToInt(h -> Integer.parseInt(h.id())).sorted().toArray();
                for (int id : hits) {
                    var request = requests.get(id-1);
                    request.overlaps++;
                    var p = project(a, segments, request);
                    if (p == null) continue;
                    request.mappings++;
                    total++;
                    request.partial |= p.start() != request.region.start() || p.end() != request.region.end();
                    write(out, id, request.name, row, a.query(), a.queryLength(), p.qStart(), p.qEnd(), a.strand(),
                            a.target(), a.targetLength(), p.start(), p.end(), p.paired(), p.block(), a.mapq(), p.cigar());
                }
            }
        }
        if (row == 0) throw new IOException("No PAF alignments");
        long missing = 0, multiple = 0, clipped = 0, shifted = 0;
        var examples = new StringJoiner(", ");
        try (var out = Files.newBufferedWriter(output.resolve("requests.tsv"))) {
            out.write("bed_row\tid\ttarget\tstart\tend\toverlaps\tmappings\tstatus\n");
            for (var r : requests) {
                var b = r.region;
                if (b.end() > targets.getOrDefault(b.chromosome(), Long.MAX_VALUE))
                    throw new IOException("BED row "+b.id()+" exceeds the declared PAF target length");
                if (r.mappings == 0) missing++;
                if (r.mappings > 1) multiple++;
                if (r.partial) clipped++;
                if (r.shifted && ++shifted <= 12) examples.add(b.id());
                write(out, b.id(), r.name, b.chromosome(), b.start(), b.end(), r.overlaps, r.mappings, r.status());
            }
        }
        if (shifted > 0) warnings.add(shifted+" requests start at a repeated insertion coordinate. The 0.1.29 binary "
                +"advances past a paired position and may lose a hit. Review BED rows "+examples+(shifted > 12 ? ", ..." : "."));
        if (missing > 0) warnings.add(missing+" requests without a mapping. Check target names and spans in requests.tsv.");
        if (multiple > 0) warnings.add(multiple+" requests have multiple mappings. Review all hits before choosing one.");
        if (clipped > 0) warnings.add(clipped+" requests have clipped mappings. Compare target endpoints with requests.tsv.");
        return total;
    }
}
