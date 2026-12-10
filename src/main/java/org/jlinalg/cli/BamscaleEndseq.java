/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import org.jlinalg.genetics.BedGraphSignals.Segment;
import org.jlinalg.genetics.BigWigWriter;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Native coverage for the two distinct single-end END-seq strand conventions. */
public final class BamscaleEndseq {
    private BamscaleEndseq() {}

    public static final String HELP = """
        bamscale endseq --bam COORDINATE_SORTED.bam --mode author|bamscale --out NEW
          [--blacklist BED] [--mapq Q] [--region CHROM[:START-END]] [--binsize N]
        Coordinates are zero-based and half-open. Both tracks use the same whole-input
        retained-read RPM denominator, including reads outside the reporting region.
        author follows P011's deposited BED6/bedtools workflow: MAPQ >=3, exclude
        blacklist overlaps and hap/random/chrUn/chrM substrings, span deletions and
        introns, keep duplicate/secondary/supplementary/QC-fail records, SAM +/-.
        Supply the matching study blacklist for historical filtering. Author binsize is 1.
        bamscale follows 0.0.9 endseq custom-RPM strand tracks: default MAPQ 0, remove
        duplicates/secondary/supplementary/QC-fail, positive = reverse SAM alignment,
        M coverage, default 20-bp bins. Optional blacklist removes whole intersecting
        reads before scaling in either mode. Supply coordinate-sorted single-end BAM.
        Output positive.bw, negative.bw and summary.tsv. Both tracks are nonnegative.
        The upstream adapter supports additional transformed tracks and scaling choices.
        """;

    private static final Set<String> OPTIONS = Set.of("bam","mode","out","blacklist","mapq","region","binsize");
    private static final BigWigWriter.Options STORAGE =
        new BigWigWriter.Options(true, 1024, 256, 1L << 30, false, true);
    private static final MathContext BEDTOOLS_PRECISION = new MathContext(6, RoundingMode.HALF_EVEN);

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("BAMscale", "endseq", opts, out, err,
                (work, manifest, warnings) -> analyze(opts, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bamscale endseq --help.");
            return 2;
        }
    }

    private record Window(String chromosome, int start, int end) {
        static Window parse(String value, Map<String,Long> dictionary) {
            if (value == null) return null;
            String chromosome = value;
            String[] bounds = null;
            if (!dictionary.containsKey(value)) {
                int colon = value.lastIndexOf(':');
                if (colon < 1) throw new IllegalArgumentException("Unknown --region chromosome: " + value);
                chromosome = value.substring(0, colon);
                bounds = value.substring(colon + 1).split("-", -1);
            }
            Long length = dictionary.get(chromosome);
            if (length == null || (bounds != null && bounds.length != 2))
                throw new IllegalArgumentException("Use --region CHROM or CHROM:START-END from the BAM header");
            int start = bounds == null ? 0 : Integer.parseInt(bounds[0]);
            int end = bounds == null ? length.intValue() : Integer.parseInt(bounds[1]);
            if (start < 0 || end <= start || end > length)
                throw new IllegalArgumentException("Region must be a positive-width zero-based interval inside " + chromosome);
            return new Window(chromosome, start, end);
        }
    }

    private enum Decision { RETAINED, UNMAPPED, MAPQ, FLAGS, NAME_FILTER, BLACKLIST }

    private record Filter(boolean author, int mapq, AtaqvBed.Exclusions blacklist) {
        Decision classify(SAMRecord read) {
            if (read.getReadPairedFlag())
                throw new IllegalArgumentException("Paired record " + read.getReadName() + ": supply a single-end library");
            if (read.getReadUnmappedFlag()) return Decision.UNMAPPED;
            if (read.getMappingQuality() < mapq) return Decision.MAPQ;
            if (!author && (read.getFlags() & (0x100 | 0x200 | 0x400 | 0x800)) != 0) return Decision.FLAGS;
            if (author && (excludedName(read.getReferenceName()) || excludedName(read.getReadName()))) return Decision.NAME_FILTER;
            int start = read.getAlignmentStart() - 1;
            int end = read.getAlignmentEnd();
            if (start < 0 || end <= start || read.getCigar().getReferenceLength() == 0)
                throw new IllegalArgumentException("Mapped record " + read.getReadName() + " needs a positive reference-consuming CIGAR span");
            if (blacklist != null && blacklist.overlaps(read.getReferenceName(), start, end)) return Decision.BLACKLIST;
            return Decision.RETAINED;
        }

        private static boolean excludedName(String value) {
            return value.contains("hap") || value.contains("random") || value.contains("chrUn") || value.contains("chrM");
        }
    }

    private static SamReader open(Path file) throws IOException {
        SamReader reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(file);
        if (reader.type() != SamReader.Type.BAM_TYPE && reader.type() != SamReader.Type.BAM_CSI_TYPE) {
            reader.close();
            throw new IOException("Supply BAM input for single-end END-seq coverage: " + file);
        }
        return reader;
    }

    private static final class Counts {
        final long[] decisions = new long[Decision.values().length];
        long positive;
        long negative;
        long unhandledCigar;
        long retained() { return decisions[Decision.RETAINED.ordinal()]; }
    }

    private static void analyze(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings)
        throws IOException {
        String mode = FollowupSupport.required(options, "mode");
        if (!Set.of("author", "bamscale").contains(mode))
            throw new IllegalArgumentException("--mode must be author or bamscale");
        boolean author = mode.equals("author");
        int binsize = FollowupSupport.integer(options, "binsize", author ? 1 : 20, 1, Integer.MAX_VALUE);
        if (author && binsize != 1) throw new IllegalArgumentException("The deposited author workflow is per-base; use --binsize 1");
        Path file = Path.of(FollowupSupport.required(options, "bam")).toAbsolutePath().normalize();
        BasicFileAttributes startStamp = Files.readAttributes(file, BasicFileAttributes.class);
        Path mask = options.containsKey("blacklist") ? Path.of(options.get("blacklist")) : null;
        BasicFileAttributes maskStamp = mask == null ? null : Files.readAttributes(mask, BasicFileAttributes.class);
        String bamDigest = FollowupSupport.hash(file);
        String maskDigest = mask == null ? null : FollowupSupport.hash(mask);
        var filter = new Filter(author, FollowupSupport.integer(options, "mapq", author ? 3 : 0, 0, 255),
            mask == null ? null : AtaqvBed.exclusions(List.of(mask)));
        if (author && mask == null)
            warnings.add("No blacklist was supplied. Supply P011's hg19.BLACKLISTED.MERGED.bed for the deposited filtering.");
        var dictionary = new LinkedHashMap<String,Long>();
        Counts counts = new Counts();
        Window requested;
        try (var reader = open(file)) {
            for (var seq : reader.getFileHeader().getSequenceDictionary().getSequences()) {
                if (seq.getSequenceLength() < 1) throw new IOException("BAM reference lengths must be positive");
                dictionary.put(seq.getSequenceName(), (long)seq.getSequenceLength());
            }
            if (dictionary.isEmpty()) throw new IOException("Supply a BAM with a reference sequence dictionary");
            requested = Window.parse(options.get("region"), dictionary);
            int lastReference = -1;
            int lastStart = -1;
            for (SAMRecord read : reader) {
                Decision decision = filter.classify(read);
                counts.decisions[decision.ordinal()]++;
                if (decision != Decision.RETAINED) continue;
                int reference = read.getReferenceIndex();
                int start = read.getAlignmentStart();
                if (reference < lastReference || (reference == lastReference && start < lastStart))
                    throw new IOException("Sort BAM by coordinate before computing END-seq coverages");
                if (read.getAlignmentEnd() > dictionary.get(read.getReferenceName()))
                    throw new IOException("Alignment extends beyond BAM chromosome length: " + read.getReadName());
                lastReference = reference;
                lastStart = start;
                if (author != read.getReadNegativeStrandFlag()) counts.positive++;
                else counts.negative++;
                if (!author && read.getCigar().getCigarElements().stream().anyMatch(
                    c -> c.getOperator() == CigarOperator.EQ || c.getOperator() == CigarOperator.X)) counts.unhandledCigar++;
            }
        }
        if (counts.unhandledCigar > 0)
            warnings.add("BAMscale 0.0.9 ignores = and X without advancing its coverage cursor. Affected retained alignments: " + counts.unhandledCigar);
        if (counts.retained() == 0)
            warnings.add("Zero reads passed the whole-input filters. RPM is undefined; both BigWigs contain no observations. Check assembly, MAPQ and blacklist.");
        float factor = counts.retained() == 0 ? 0 : (float)(1_000_000.0 / counts.retained());
        var positive = new ArrayList<Segment>();
        var negative = new ArrayList<Segment>();
        if (counts.retained() > 0) {
            generate(file, dictionary, requested, filter, binsize, factor, positive, negative);
            if (positive.isEmpty() || negative.isEmpty()) warnings.add("One or both output tracks contain no reported intervals. Check the selected region, strand, filtered reads and final-bin rule.");
        }
        verifyStamp(file, startStamp);
        if (mask != null) verifyStamp(mask, maskStamp);
        BigWigWriter.write(work.resolve("positive.bw"), dictionary, positive, STORAGE, () -> {});
        BigWigWriter.write(work.resolve("negative.bw"), dictionary, negative, STORAGE, () -> {});
        try (var writer = Files.newBufferedWriter(work.resolve("summary.tsv"))) {
            writer.write("metric\tvalue\nmode\t" + mode + "\nbinsize\t" + binsize + "\nminimum_mapq\t" + filter.mapq + "\n");
            for (Decision d : Decision.values())
                writer.write(d.name().toLowerCase(Locale.ROOT) + "\t" + counts.decisions[d.ordinal()] + "\n");
            writer.write("positive_reads\t" + counts.positive + "\nnegative_reads\t" + counts.negative + "\n");
            writer.write("rpm_factor\t" + (counts.retained() == 0 ? "NA" : Double.toString(1_000_000.0/counts.retained())) + "\n");
            writer.write("positive_intervals\t" + positive.size() + "\nnegative_intervals\t" + negative.size() + "\n");
        }
        manifest.put("bam_sha256", bamDigest);
        if (mask != null) manifest.put("blacklist_sha256", maskDigest);
        manifest.put("rpm_denominator_whole_input", counts.retained());
        manifest.put("positive_strand", author ? "SAM forward" : "SAM reverse");
        manifest.put("reference_convention", author ? "P011 ENDseq_pipeline_pub/Snakefile" : "BAMscale 0.0.9 endseq, unsmoothed custom RPM");
    }

    private static void verifyStamp(Path file, BasicFileAttributes before) throws IOException {
        var after = Files.readAttributes(file, BasicFileAttributes.class);
        if (before.size() != after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())
                || !java.util.Objects.equals(before.fileKey(), after.fileKey()))
            throw new IOException("Input changed during coverage calculation; supply a stable copy of " + file);
    }

    private static void generate(Path file, Map<String,Long> dictionary, Window requested, Filter filter, int bin,
                                 float factor, List<Segment> positive, List<Segment> negative) throws IOException {
        Sweep plus = null;
        Sweep minus = null;
        String chromosome = null;
        var authorValues = new HashMap<Long,Double>();
        try (var reader = open(file)) {
            for (SAMRecord read : reader) {
                if (read.getReadUnmappedFlag() || (requested != null && !requested.chromosome.equals(read.getReferenceName()))) continue;
                if (filter.classify(read) != Decision.RETAINED) continue;
                String ref = read.getReferenceName();
                if (!ref.equals(chromosome)) {
                    if (plus != null) { plus.finish(); minus.finish(); }
                    chromosome = ref;
                    int length = dictionary.get(ref).intValue();
                    Window window = requested == null ? new Window(ref, 0, length) : requested;
                    plus = new Sweep(new Track(window, length, bin, filter.author, factor, positive, authorValues));
                    minus = new Sweep(new Track(window, length, bin, filter.author, factor, negative, authorValues));
                }
                int start = read.getAlignmentStart() - 1;
                Sweep target = filter.author != read.getReadNegativeStrandFlag() ? plus : minus;
                target.flush(start);
                if (filter.author) {
                    target.interval(start, read.getAlignmentEnd());
                } else {
                    long pos = start;
                    for (CigarElement c : read.getCigar().getCigarElements()) {
                        switch (c.getOperator()) {
                            case M -> { target.interval(pos, pos + c.getLength()); pos += c.getLength(); }
                            case D, N, P -> pos += c.getLength();
                            default -> { /* Upstream I/S/H and unhandled =/X do not advance. */ }
                        }
                    }
                }
            }
            if (plus != null) { plus.finish(); minus.finish(); }
        }
    }

    private static final class Sweep {
        private final TreeMap<Long,Long> events = new TreeMap<>();
        private final Track track;
        private long last;
        private long depth;

        Sweep(Track track) { this.track = track; }

        void interval(long start, long end) {
            start = Math.max(start, track.computeStart);
            end = Math.min(end, track.computeEnd);
            if (start >= end) return;
            events.merge(start, 1L, Long::sum);
            events.merge(end, -1L, Long::sum);
        }

        void flush(long limit) throws IOException {
            while (!events.isEmpty() && events.firstKey() <= limit) {
                var next = events.pollFirstEntry();
                if (depth > 0 && next.getKey() > last) track.cover(last, next.getKey(), depth);
                last = next.getKey();
                depth = Math.addExact(depth, next.getValue());
            }
        }

        void finish() throws IOException {
            flush(Long.MAX_VALUE);
            if (depth != 0) throw new IOException("Unbalanced coverage endpoints");
            track.finishBlock();
        }
    }

    private static final class Track {
        private final Window window;
        private final int bin;
        private final boolean author;
        private final float factor;
        private final List<Segment> rows;
        private final Map<Long,Double> authorValues;
        private final long computeStart;
        private final long computeEnd;
        private final long eligibleBins;
        private long block = -1;
        private final float[] sums = new float[25];

        Track(Window window, int length, int bin, boolean author, float factor,
              List<Segment> rows, Map<Long,Double> authorValues) {
            this.window = window;
            this.bin = bin;
            this.author = author;
            this.factor = factor;
            this.rows = rows;
            this.authorValues = authorValues;
            this.eligibleBins = Math.max(0L, (long)length / bin - 1);
            long width = 25L * bin;
            computeStart = author ? window.start : window.start / width * width;
            computeEnd = author ? window.end : Math.min(eligibleBins * bin, ((window.end + width - 1) / width) * width);
        }

        void cover(long start, long end, long depth) throws IOException {
            if (author) {
                double value = authorValues.computeIfAbsent(depth, d -> {
                    if (factor == 1) return (double)d.floatValue();
                    float scaled = d * factor;
                    // genomecov writes C++ defaultfloat with six significant digits before bedGraphToBigWig.
                    return (double)new BigDecimal((double)scaled).round(BEDTOOLS_PRECISION).floatValue();
                });
                emit(start, end, value);
                return;
            }
            while (start < end) {
                long index = start / bin;
                long id = index / 25;
                if (id != block) { finishBlock(); block = id; }
                long stop = Math.min(end, (index + 1) * bin);
                int slot = (int)(index % 25);
                float sum = sums[slot];
                long count = stop - start;
                if ((double)sum + (double)depth * count <= 16_777_216) {
                    sums[slot] = sum + depth * count;
                } else {
                    for (long j = 0; j < count; j++) sum += (float)depth;
                    sums[slot] = sum;
                }
                start = stop;
            }
        }

        void finishBlock() throws IOException {
            if (block < 0) return;
            boolean observed = false;
            int n = (int)Math.min(25, eligibleBins - block * 25);
            for (int i = 0; i < n; i++) {
                float scaled = (sums[i] / bin) * factor;
                float hundred = (float)((double)scaled * 100.0);
                sums[i] = (float)(Math.floor((double)hundred + 0.5) / 100.0);
                observed |= sums[i] != 0;
            }
            if (observed) {
                for (int i = 0; i < n; i++) {
                    long start = (block * 25 + i) * bin;
                    emit(start, start + bin, sums[i]);
                }
            }
            java.util.Arrays.fill(sums, 0);
        }

        void emit(long start, long end, double value) throws IOException {
            start = Math.max(start, window.start);
            end = Math.min(end, window.end);
            if (end <= start) return;
            if (!rows.isEmpty()) {
                int previous = rows.size() - 1;
                Segment last = rows.get(previous);
                if (last.chromosome().equals(window.chromosome) && last.end() == start && last.value() == value) {
                    rows.set(previous, new Segment(window.chromosome, last.start(), end, value));
                    return;
                }
            }
            if (rows.size() >= 10_000_000)
                throw new IOException("Track exceeds ten million intervals; use --region to restrict output while retaining the full-library RPM denominator");
            rows.add(new Segment(window.chromosome, start, end, value));
        }
    }
}
