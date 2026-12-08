/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Fragment counting after the two CIRIquant v1.1.3 alignments, without RNase R correction. */
final class CiriJunctions {
    private CiriJunctions() {}
    static final String HELP = """
        ciri quantify --circles CIRIQUANT.bed --genome-bam GENOME.bam --junction-bam JUNCTION.bam --out NEW
            [--anchor 5] [--library-type 0|1|2] [--no-fsj true|false]
            Use coordinate-sorted alignments from the same library and CIRIquant's 1-based inclusive BED6.
            Counts unique fragments across back-splice (BSJ) and forward-splice (FSJ) junctions.
            junctions.tsv includes positive evidence; reported=true marks the original GTF's BSJ-positive rows.
            Inputs start after alignment. Counts and junction ratios are uncorrected for RNase R.
        """;

    private record Circle(String chrom, int start, int end, String id, String strand) {}
    private record Mate(String name, int side) {
        static Mate of(SAMRecord read) {
            int flags = read.getFlags();
            return new Mate(read.getReadName(), ((flags >> 6) & 1) - ((flags >> 7) & 1));
        }
    }
    private record Candidate(Mate mate, Circle circle, int aligned) {}
    private record Boundary(Circle circle, boolean start, int rank) {}
    private record Forward(Circle circle, int contig, int rank) {}
    private record Stats(long total, long mapped, long sharedFsjMates) {}
    private static final Pattern PAIR_SUFFIX = Pattern.compile("(.+)[/_-][12]");

    static String fragment(String name) {
        var match = PAIR_SUFFIX.matcher(name);
        return match.find() ? match.group(1) : name;
    }

    private static Map<String,Circle> loadCircles(Path path) throws IOException {
        Map<String,Circle> circles = new LinkedHashMap<>();
        try (var reader = GwasE2gTsv.open(path)) {
            String line;
            int row = 0;
            while ((line = reader.readLine()) != null) {
                row++;
                String[] f = line.split("\t", -1);
                if (f.length < 6) throw new IOException("Expected six CIRIquant BED fields at row " + row);
                var c = new Circle(f[0], Integer.parseInt(f[1]), Integer.parseInt(f[2]), f[3], f[5]);
                if (c.start < 1 || c.end < c.start || c.chrom.isEmpty() || !c.id.startsWith(c.chrom + ":")
                        || !Set.of("+", "-").contains(c.strand))
                    throw new IOException("Invalid CIRIquant coordinates, contig-prefixed ID or strand at row " + row);
                circles.put(c.id, c);
            }
        }
        return circles;
    }

    private static SamReader open(Path path) {
        return SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(path);
    }

    /** Count M, = and X reference bases within a zero-based half-open interval, as in pysam.get_overlap. */
    static long overlap(SAMRecord read, long left, long right) {
        long pos = read.getAlignmentStart() - 1L, count = 0;
        for (var part : read.getCigar().getCigarElements()) {
            var op = part.getOperator();
            if (!op.consumesReferenceBases()) continue;
            long next = pos + part.getLength();
            if (op.consumesReadBases())
                count += Math.max(0, Math.min(next, right) - Math.max(pos, left));
            pos = next;
            if (pos >= right) break;
        }
        return count;
    }

    private static int aligned(SAMRecord read) {
        int sum = 0;
        for (var part : read.getCigar().getCigarElements()) {
            var op = part.getOperator();
            if (op.consumesReadBases() && op.consumesReferenceBases()) sum += part.getLength();
        }
        return sum;
    }

    private static boolean retainedStrand(SAMRecord read, Mate mate, Circle c, int library) {
        if (library == 0) return true;
        boolean same = read.getReadNegativeStrandFlag() == c.strand.equals("-");
        return same == ((mate.side > 0) == (library == 1));
    }

    private static void selectPaired(Map<String,Integer> sides, List<Candidate> pending,
                                     Map<Mate,Candidate> candidates) {
        for (var candidate : pending) {
            Mate m = candidate.mate;
            int otherSide = 1 << (1 - m.side);
            if ((sides.get(fragment(m.name)) & otherSide) != 0) candidates.put(m, candidate);
        }
        sides.clear();
        pending.clear();
    }

    private static Map<Mate,Candidate> junctions(Path bam, Map<String,Circle> circles, int anchor,
                                                 int library) throws IOException {
        var candidates = new HashMap<Mate,Candidate>();
        var sides = new HashMap<String,Integer>();
        var pending = new ArrayList<Candidate>();
        try (var sam = open(bam)) {
            var dict = sam.getFileHeader().getSequenceDictionary();
            for (var sq : dict.getSequences())
                if (!circles.containsKey(sq.getSequenceName()))
                    throw new IOException("Junction BAM contig absent from --circles: " + sq.getSequenceName());
            int current = -1;
            for (var read : sam) {
                if (read.getReadUnmappedFlag() || read.isSecondaryOrSupplementary()) continue;
                int index = read.getReferenceIndex();
                if (index != current) {
                    if (index < current) throw new IOException("Junction BAM must be grouped in reference header order");
                    selectPaired(sides, pending, candidates);
                    current = index;
                }
                Circle circle = circles.get(read.getReferenceName());
                Mate mate = Mate.of(read);
                if (!retainedStrand(read, mate, circle, library)) continue;
                sides.merge(fragment(mate.name), 1 << (mate.side + 1), (a, b) -> a | b);
                long middle = dict.getSequence(index).getSequenceLength() / 2;
                if (read.getMappingQuality() > 10 && overlap(read, middle - anchor, middle + anchor) >= 2L * anchor)
                    pending.add(new Candidate(mate, circle, aligned(read)));
            }
            selectPaired(sides, pending, candidates);
        }
        return candidates;
    }

    private static boolean linear(CigarElement end) {
        return end.getOperator() == CigarOperator.M && end.getLength() >= 5;
    }
    private static boolean mapped(CigarElement end) {
        return end.getOperator() == CigarOperator.M || end.getLength() <= 10;
    }

    /* The original assigns one FSJ circle per mate, overwriting in Python 2 dictionary
       iteration order. Reproduce CPython 2.7's 64-bit default unsalted string-key order. */
    private static final class CircleOrder {
        private Circle[] slots = new Circle[8];
        private int used;
        private static long hash(Circle circle) {
            byte[] bytes = circle.id.getBytes(StandardCharsets.UTF_8);
            long h = (bytes[0] & 255L) << 7;
            for (byte b : bytes) h = (h * 1000003L) ^ (b & 255L);
            h ^= bytes.length;
            return h == -1L ? -2L : h;
        }
        private void place(Circle c) {
            long perturb = hash(c);
            int mask = slots.length - 1, i = (int)perturb & mask;
            while (slots[i] != null) {
                i = (5 * i + 1 + (int)perturb) & mask;
                perturb >>>= 5;
            }
            slots[i] = c;
        }
        void add(Circle c) {
            place(c);
            used++;
            if (3L * used < 2L * slots.length) return;
            int target = Math.multiplyExact(used, used > 50000 ? 2 : 4);
            int size = Math.multiplyExact(Integer.highestOneBit(target), 2);
            Circle[] previous = slots;
            slots = new Circle[size];
            for (var item : previous) if (item != null) place(item);
        }
    }

    private static Map<String,NavigableMap<Integer,List<Boundary>>> boundaries(Collection<Circle> circles) {
        var orders = new HashMap<String,CircleOrder>();
        for (var c : circles) orders.computeIfAbsent(c.chrom, ignored -> new CircleOrder()).add(c);
        var index = new HashMap<String,NavigableMap<Integer,List<Boundary>>>();
        for (var entry : orders.entrySet()) {
            var tree = new TreeMap<Integer,List<Boundary>>();
            int rank = 0;
            for (var c : entry.getValue().slots) {
                if (c == null) continue;
                tree.computeIfAbsent(c.start, ignored -> new ArrayList<>()).add(new Boundary(c, true, rank));
                tree.computeIfAbsent(c.end, ignored -> new ArrayList<>()).add(new Boundary(c, false, rank));
                rank++;
            }
            index.put(entry.getKey(), tree);
        }
        return index;
    }

    private static Stats genomic(Path bam, Collection<Circle> circles, Map<Mate,Candidate> candidates,
                                 Set<Mate> rejected, Map<Mate,Forward> forwards, int anchor,
                                 boolean noFsj, List<String> warnings) throws IOException {
        var index = boundaries(circles);
        long total = 0, unmapped = 0;
        var shared = new HashSet<Mate>();
        try (var sam = open(bam)) {
            var dict = sam.getFileHeader().getSequenceDictionary();
            var absent = index.keySet().stream().filter(c -> dict.getSequence(c) == null).sorted().toList();
            if (!index.isEmpty() && absent.size() == index.size())
                throw new IOException("Genome BAM and circle candidates have no chromosome names in common");
            if (!absent.isEmpty()) warnings.add("Genome BAM lacks candidate chromosomes " + absent + ". Check the assembly and chromosome names.");
            for (var read : sam) {
                boolean primary = !read.isSecondaryOrSupplementary();
                if (primary) total++;
                if (read.getReadUnmappedFlag() || ((read.getFlags() & 8) != 0 && primary)) unmapped++;
                if (read.getReadUnmappedFlag()) continue;
                var sites = index.get(read.getReferenceName());
                if (sites == null) continue;
                Mate mate = Mate.of(read);
                var candidate = candidates.get(mate);
                if (candidate == null && noFsj) continue;
                var cigar = read.getCigar();
                if (cigar.isEmpty()) throw new IOException("Mapped alignment has an empty CIGAR");
                var first = cigar.getFirstCigarElement();
                var last = cigar.getLastCigarElement();
                if (candidate != null && (candidate.aligned <= aligned(read) + 5 || linear(first) && linear(last)
                        || read.getMappingQuality() <= 10 || !primary)) rejected.add(mate);
                if (noFsj || read.getSupplementaryAlignmentFlag() || read.getMappingQuality() <= 10
                        || !mapped(first) || !mapped(last)) continue;
                var nearby = sites.subMap(read.getAlignmentStart(), true, read.getAlignmentEnd(), true);
                for (var entry : nearby.entrySet()) {
                    int position = entry.getKey();
                    for (var site : entry.getValue()) {
                        long left = site.start ? position - 1L : position - (long)anchor;
                        if (overlap(read, left, left + anchor) < anchor) continue;
                        int contig = read.getReferenceIndex();
                        var previous = forwards.get(mate);
                        if (previous != null && !previous.circle.equals(site.circle)) shared.add(mate);
                        if (previous == null || contig > previous.contig || contig == previous.contig && site.rank > previous.rank)
                            forwards.put(mate, new Forward(site.circle, contig, site.rank));
                    }
                }
            }
        }
        return new Stats(total, total - unmapped, shared.size());
    }

    private static void add(Map<Circle,SortedSet<String>> target, Circle circle, Mate mate) {
        target.computeIfAbsent(circle, ignored -> new TreeSet<>()).add(fragment(mate.name));
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var pathKeys = List.of("circles", "genome-bam", "junction-bam");
        var paths = new HashMap<String,Path>();
        for (String key : pathKeys) paths.put(key, SpageCli.input(options, key, manifest));
        int anchor = FollowupSupport.integer(options, "anchor", 5, 1, Integer.MAX_VALUE);
        int library = FollowupSupport.integer(options, "library-type", 0, 0, 2);
        boolean noFsj = FollowupSupport.bool(options, "no-fsj", false);
        var circles = loadCircles(paths.get("circles"));
        var candidates = junctions(paths.get("junction-bam"), circles, anchor, library);
        var rejected = new HashSet<Mate>();
        var forwards = new HashMap<Mate,Forward>();
        var stats = genomic(paths.get("genome-bam"), circles.values(), candidates, rejected, forwards, anchor, noFsj, warnings);
        var bsj = new HashMap<Circle,SortedSet<String>>();
        var fsj = new HashMap<Circle,SortedSet<String>>();
        candidates.forEach((m,c) -> { if (!rejected.contains(m)) add(bsj, c.circle, m); });
        forwards.forEach((m,f) -> { if (!candidates.containsKey(m) || rejected.contains(m)) add(fsj, f.circle, m); });
        long circular = 0;
        int reported = 0;
        var order = Comparator.comparing(Circle::chrom).thenComparingInt(Circle::start)
                .thenComparingInt(Circle::end).thenComparing(Circle::id);
        try (var table = VariantScoreAnalysis.output(dir, "junctions.tsv", "circ_id", "chrom", "start", "end",
                        "strand", "bsj", "fsj", "junction_ratio", "reads_per_million_mapped", "reported");
             var ids = VariantScoreAnalysis.output(dir, "bsj-fragments.tsv", "fragment", "circ_id")) {
            for (var c : circles.values().stream().sorted(order).toList()) {
                var back = bsj.get(c);
                int b = back == null ? 0 : back.size();
                int f = fsj.containsKey(c) ? fsj.get(c).size() : 0;
                if (b == 0 && f == 0) continue;
                if (b > 0 && stats.mapped <= 0) throw new IOException("BSJ support with a nonpositive original mapped-read denominator");
                String rpm = stats.mapped > 0 ? Double.toString(2e6 * b / stats.mapped) : "NA";
                table.printRecord(c.id, c.chrom, c.start, c.end, c.strand, b, f, 2.0 * b / (2.0 * b + f), rpm, b > 0);
                if (b == 0) continue;
                reported++;
                circular += 2L * b;
                for (String name : back) ids.printRecord(name, c.id);
            }
        }
        manifest.put("source_release", "CIRIquant v1.1.3");
        manifest.put("anchor", anchor);
        manifest.put("library_type", library);
        manifest.put("no_fsj", noFsj);
        manifest.put("total_reads", stats.total);
        manifest.put("mapped_reads", stats.mapped);
        manifest.put("circular_reads", circular);
        manifest.put("candidate_circles", circles.size());
        manifest.put("bsj_positive_circles", reported);
        manifest.put("mates_overlapping_multiple_fsj_circles", stats.sharedFsjMates);
        if (stats.sharedFsjMates > 0)
            warnings.add(stats.sharedFsjMates + " mates support multiple FSJ candidates. Assignment follows the default 64-bit CPython 2.7 CIRIquant iteration order. A hash-randomized original runtime may differ.");
        if (reported == 0) warnings.add("No circle has a retained back-splice fragment. Check candidate coordinates, assembly, library type and aligned read coverage.");
        for (String key : pathKeys)
            if (!Objects.equals(manifest.get(key + "_sha256"), FollowupSupport.hash(paths.get(key))))
                throw new IOException("Input changed during analysis: --" + key);
    }
}
