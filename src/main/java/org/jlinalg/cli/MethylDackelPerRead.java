/* SPDX-License-Identifier: GPL-3.0-or-later
 * MethylDackel 0.5.2 perRead semantics, copyright (c) 2019 Devon Ryan and contributors (MIT).
 * See META-INF/LICENSE-MethylDackel.txt.
 */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.reference.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MethylDackelPerRead {
    private MethylDackelPerRead() {}
    static final String HELP = """
        methyldackel per-read --reference FASTA --bam BAM|CRAM --out NEW
            [--region CHR[:START-END]] [--min-mapq 10] [--min-phred 5]
            [--require-flags 0] [--ignore-flags 0] [--quality-mode source|strict]
        reads.tsv gives read name, contig, zero-based alignment start, percent methylation and
        informative CpG observations. Each alignment, including a mate, gets a separate row.
        Source mode follows MethylDackel 0.5.2 base-quality traversal. Strict mode checks every base.
        """;
    private static final int CHUNK = 1_000_000;
    private record Region(String contig, int first, int last) {
        static Region parse(String value, SAMSequenceDictionary dictionary) throws IOException {
            if (value == null) return null;
            SAMSequenceRecord seq = dictionary.getSequence(value);
            if (seq != null) return new Region(value, 1, seq.getSequenceLength());
            int colon = value.lastIndexOf(':');
            if (colon <= 0) throw new IOException("Unknown contig or invalid --region " + value);
            String contig = value.substring(0, colon);
            seq = dictionary.getSequence(contig);
            String[] bounds = value.substring(colon+1).replace(",", "").split("-", -1);
            if (seq == null || bounds.length != 2) throw new IOException("Use CHR or CHR:START-END from the alignment dictionary");
            int first = Integer.parseInt(bounds[0]), last = Integer.parseInt(bounds[1]);
            if (first < 1 || last < first || first > seq.getSequenceLength()) throw new IOException("Invalid --region bounds");
            return new Region(contig, first, Math.min(last, seq.getSequenceLength()));
        }
    }
    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var opts = FollowupSupport.options(args, Set.of("reference","bam","out","region","min-mapq","min-phred",
                    "require-flags","ignore-flags","quality-mode"));
            return VariantScoreAnalysis.execute("MethylDackel", "per-read", opts, out, err,
                    (work, manifest, warnings) -> analyze(opts, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See methyldackel --help.");
            return 2;
        }
    }

    private static Path file(Path path) throws IOException {
        if (!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
        return path;
    }

    private static void analyze(Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Path fasta = file(Path.of(FollowupSupport.required(opts,"reference")));
        Path bam = file(Path.of(FollowupSupport.required(opts,"bam")));
        var index = new FastaSequenceIndex(file(Path.of(fasta + ".fai")));
        if (fasta.toString().endsWith(".gz") || fasta.toString().endsWith(".bgz")) file(Path.of(fasta + ".gzi"));
        int mapq = FollowupSupport.integer(opts,"min-mapq",10,0,255);
        int phred = FollowupSupport.integer(opts,"min-phred",5,1,255);
        int require = FollowupSupport.integer(opts,"require-flags",0,0,65535);
        int ignore = FollowupSupport.integer(opts,"ignore-flags",0,0,65535);
        String mode = opts.getOrDefault("quality-mode","source");
        if (!Set.of("source","strict").contains(mode)) throw new IOException("--quality-mode must be source or strict");
        boolean historical = mode.equals("source");
        try (var reader = SamReaderFactory.makeDefault().referenceSequence(fasta).validationStringency(ValidationStringency.SILENT).open(bam);
             var reference = ReferenceSequenceFileFactory.getReferenceSequenceFile(fasta);
             var writer = Files.newBufferedWriter(work.resolve("reads.tsv"))) {
            if (!reference.isIndexed()) throw new VariantScoreAnalysis.Unavailable("Provide an indexed FASTA with its adjacent .fai and BGZF .gzi where applicable");
            if (!reader.hasIndex()) throw new VariantScoreAnalysis.Unavailable("Index the coordinate-sorted alignment with samtools index and retry");
            if (reader.getFileHeader().getSortOrder() != SAMFileHeader.SortOrder.coordinate) throw new IOException("Use a coordinate-sorted BAM or CRAM");
            var dictionary = reader.getFileHeader().getSequenceDictionary();
            Region region = Region.parse(opts.get("region"), dictionary);
            for (var seq : dictionary.getSequences()) {
                if (region != null && !seq.getSequenceName().equals(region.contig())) continue;
                if (!index.hasIndexEntry(seq.getSequenceName()) || index.getIndexEntry(seq.getSequenceName()).getSize() != seq.getSequenceLength())
                    throw new IOException("Reference contig or length differs from alignment dictionary for " + seq.getSequenceName());
            }
            var ref = new ReferenceWindow(reference);
            long rows = 0, empty = 0, low = 0, terminal = 0, extended = 0;
            try (var iter = region == null ? reader.iterator() : reader.query(region.contig(),region.first(),region.last(),false)) {
                while (iter.hasNext()) {
                    var read = iter.next();
                    int start = read.getAlignmentStart();
                    if (read.getReferenceIndex() < 0 || start < 1 || (region != null && start < region.first())) continue;
                    int flags = read.getFlags();
                    if (read.getMappingQuality() < mapq || (flags & ignore) != 0 || (require != 0 && (flags & require) == 0)) continue;
                    int origin = region == null ? 0 : region.first()-1;
                    long blockEnd = origin + (((long)start-1-origin)/CHUNK+1)*CHUNK;
                    if (region != null) blockEnd = Math.min(blockEnd,region.last());
                    long sourceEnd = blockEnd + 10_001;
                    var seq = dictionary.getSequence(read.getReferenceIndex());
                    ref.select(seq.getSequenceName(),seq.getSequenceLength());
                    var count = measure(read,ref,phred,historical,sourceEnd);
                    int total = count.methylated + count.unmethylated;
                    String percent = total == 0 ? "0.0" : new java.math.BigDecimal(100.0*count.methylated/total)
                            .setScale(6, java.math.RoundingMode.HALF_EVEN).toPlainString();
                    writer.write(read.getReadName()+"\t"+seq.getSequenceName()+"\t"+(start-1)+"\t"+percent+"\t"+total+"\n");
                    rows++; if (total == 0) empty++;
                    low += count.low; terminal += count.terminal;
                    if (historical && read.getAlignmentEnd() > sourceEnd) extended++;
                }
            }
            manifest.put("source_release","MethylDackel 0.5.2"); manifest.put("quality_mode",mode);
            manifest.put("reported_alignments",rows); manifest.put("zero_informative_alignments",empty);
            manifest.put("low_quality_cursor_events",low); manifest.put("terminal_quality_events",terminal);
            manifest.put("source_window_overruns",extended);
            manifest.put("input_bam_sha256",FollowupSupport.hash(bam)); manifest.put("reference_sha256",FollowupSupport.hash(fasta));
            if (rows == 0) warnings.add("No alignments passed the selected region, mapping quality and flags. Check the contig and filters.");
            if (historical && low > 0) warnings.add("MethylDackel 0.5.2 advances after a low-quality base and evaluates the following base without a second quality test. Use --quality-mode strict for independent per-base filtering.");
            if (terminal > 0) warnings.add(terminal+" alignments ended during the original low-quality cursor advance. Only in-read bases were counted.");
            if (extended > 0) warnings.add(extended+" alignments extend beyond the original reference lookup window. Use --quality-mode strict for their full aligned span.");
        }
    }

    private static final class Counts { int methylated, unmethylated, low, terminal; }

    private static Counts measure(SAMRecord read, ReferenceWindow ref, int phred, boolean historical, long sourceEnd) {
        var counts = new Counts();
        byte[] bases = read.getReadBases(), qualities = read.getBaseQualities();
        boolean top = topStrand(read);
        int at = 0;
        long pos = read.getAlignmentStart();
        for (var element : read.getCigar().getCigarElements()) {
            var op = element.getOperator();
            int length = element.getLength();
            if (!op.consumesReadBases()) {
                if (op.consumesReferenceBases()) pos += length;
                continue;
            }
            if (!op.consumesReferenceBases()) { at += length; continue; }
            for (int i=0; i<length && at<bases.length; i++, at++, pos++) {
                if (qualities.length != 0 && Byte.toUnsignedInt(qualities[at]) < phred) {
                    counts.low++;
                    if (!historical) continue;
                    i++; at++; pos++;
                    if (at >= bases.length) { counts.terminal++; break; }
                }
                if (historical && (pos > sourceEnd || (top && pos == sourceEnd))) continue;
                if (top && ref.base(pos) == 'C' && ref.base(pos+1) == 'G') {
                    if (bases[at] == 'C') counts.methylated++;
                    else if (bases[at] == 'T') counts.unmethylated++;
                } else if (!top && ref.base(pos) == 'G' && ref.base(pos-1) == 'C') {
                    if (bases[at] == 'G') counts.methylated++;
                    else if (bases[at] == 'A') counts.unmethylated++;
                }
            }
        }
        return counts;
    }

    private static boolean topStrand(SAMRecord read) {
        Object tag = read.getAttribute("XG");
        if (tag instanceof String || tag instanceof Character) {
            String value = tag.toString();
            if (value.startsWith("C")) return true;
            if (value.startsWith("G")) return false;
        }
        if (!read.getReadPairedFlag() || read.getFirstOfPairFlag()) return !read.getReadNegativeStrandFlag();
        return read.getSecondOfPairFlag() && read.getReadNegativeStrandFlag();
    }

    private static final class ReferenceWindow {
        final ReferenceSequenceFile fasta;
        private String contig = "";
        private long first, length;
        private byte[] bases = new byte[0];
        ReferenceWindow(ReferenceSequenceFile fasta) { this.fasta = fasta; }
        void select(String name, long size) {
            if (!name.equals(contig)) { contig = name; length = size; bases = new byte[0]; }
        }
        char base(long pos) {
            if (pos < 1 || pos > length) return 'N';
            if (bases.length == 0 || pos < first || pos >= first+bases.length) {
                first = Math.max(1,((pos-1)/65536)*65536);
                bases = fasta.getSubsequenceAt(contig,first,Math.min(first+65537,length)).getBases();
            }
            return Character.toUpperCase((char)bases[(int)(pos-first)]);
        }
    }
}
