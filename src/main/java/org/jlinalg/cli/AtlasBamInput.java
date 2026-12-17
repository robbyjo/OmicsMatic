/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Locale;
import java.util.Set;
import java.util.regex.Pattern;

/** Streaming preflight for the R046 single-record 10x gene-expression layout in bamtofastq 1.3.2. */
final class AtlasBamInput {
    private AtlasBamInput() {}

    private static final String R1 = "10x_bam_to_fastq:R1(CR:CY,UR:UY)";
    private static final String R2 = "10x_bam_to_fastq:R2(SEQ:QUAL)";
    private static final String I1 = "10x_bam_to_fastq:I1(BC:QT)";
    private static final Set<String> SPECS = Set.of(R1, R2, I1);
    private static final Pattern GROUP = Pattern.compile("([A-Za-z0-9_-][A-Za-z0-9._:-]*):([0-9]{1,3})");
    private static final Pattern DEVICE = Pattern.compile("(con|prn|aux|nul|com[1-9]|lpt[1-9])(\\..*)?");

    /** Count primary rows. A width of zero leaves the combined barcode and UMI width unchecked. */
    static long check(Path file, int expectedBases) throws IOException {
        if (expectedBases < 0) throw new IOException("Expected R1 width must be nonnegative");
        long row = 0;
        try {
            if (BlockCompressedInputStream.checkTermination(file)
                    != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
                throw new IOException("Supply a complete BAM including the BGZF terminator");
            var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                    .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
            try (var stream = Files.newInputStream(file); var reader = factory.open(SamInputResource.of(stream))) {
                if (!"bam".equals(reader.type().fileExtension())) throw new IOException("Expected binary BAM input");
                var header = reader.getFileHeader();
                boolean index = checkSpecs(header);
                Set<String> groups = checkGroups(header);
                long primary = 0;
                for (SAMRecord record : reader) {
                    row++;
                    if (record.isSecondaryOrSupplementary()) continue;
                    try {
                        checkPrimary(record, groups, index, expectedBases);
                    } catch (IOException ex) {
                        throw new IOException("BAM record " + row + ". " + ex.getMessage(), ex);
                    }
                    primary++;
                }
                return primary;
            }
        } catch (RuntimeException ex) {
            throw new IOException("Invalid BAM header or record near input row " + (row + 1)
                    + ". Check BAM integrity, tag types and read group declarations", ex);
        }
    }

    private static boolean checkSpecs(SAMFileHeader header) throws IOException {
        var specs = new HashSet<String>();
        for (String comment : header.getComments()) {
            if (!comment.contains("10x_bam_to_fastq")) continue;
            String body = comment.startsWith("@CO\t") ? comment.substring(4) : comment;
            if (!SPECS.contains(body) || !specs.add(body))
                throw new IOException("Unsupported or duplicate 10x BAM directive. Allow only R1(CR:CY,UR:UY), "
                        + "R2(SEQ:QUAL) and optional I1(BC:QT) without custom sequence names");
        }
        if (!specs.contains(R1) || !specs.contains(R2))
            throw new IOException("Supply the original 10x BAM with R1(CR:CY,UR:UY) and R2(SEQ:QUAL) header comments");
        return specs.contains(I1);
    }

    private static Set<String> checkGroups(SAMFileHeader header) throws IOException {
        // Upstream splits the last colon, changes earlier colons to underscores and pads lanes to three digits.
        var stems = new HashMap<String, String>();
        var paths = new HashSet<String>();
        var ids = new HashSet<String>();
        for (var group : header.getReadGroups()) {
            String id = group.getId();
            var match = GROUP.matcher(id);
            if (!match.matches() || match.group(1).length() > 255 || match.group(1).endsWith("."))
                throw new IOException("Expected a safe 10x @RG ID ending in a colon and lane 1 to 999");
            String stem = match.group(1);
            String folder = stem.replace(':', '_').toLowerCase(Locale.ROOT);
            int lane = Integer.parseInt(match.group(2));
            if (lane == 0 || DEVICE.matcher(folder).matches())
                throw new IOException("Reserved output name or zero lane in 10x @RG ID");
            String previous = stems.putIfAbsent(folder, stem);
            if ((previous != null && !previous.equals(stem)) || !paths.add(folder + ":" + lane))
                throw new IOException("10x @RG IDs alias an output folder or FASTQ lane. Check original read groups");
            ids.add(id);
        }
        if (ids.isEmpty()) throw new IOException("Supply @RG IDs. Legacy inferred GEM groups can omit records");
        return ids;
    }

    private static void checkPrimary(SAMRecord r, Set<String> groups, boolean index, int expected) throws IOException {
        if (r.getReadPairedFlag()) throw new IOException("Expected one unpaired BAM record per 10x read pair");
        String name = r.getReadName();
        if (name == null || name.isEmpty() || name.length() > 254 || name.equals("*"))
            throw new IOException("Missing or invalid BAM read name");
        for (int i = 0; i < name.length(); i++) {
            char c = name.charAt(i);
            if (c < 33 || c > 126 || c == '@') throw new IOException("Invalid character in BAM read name");
        }
        if (!groups.contains(tag(r, "RG"))) throw new IOException("RG must match a declared 10x read group");
        int width = checkPair(r, "CR", "CY") + checkPair(r, "UR", "UY");
        if (expected != 0 && width != expected)
            throw new IOException("CR and UR give R1 width " + width + ". Expected " + expected + " bases");
        if (index) checkPair(r, "BC", "QT");
        byte[] bases = r.getReadBases(), qualities = r.getBaseQualities();
        if (bases.length == 0 || bases.length != qualities.length)
            throw new IOException("Supply complete matching R2 SEQ and QUAL");
        for (int i = 0; i < bases.length; i++) {
            if ("ACGTN".indexOf(bases[i]) < 0 || qualities[i] < 0 || qualities[i] > 93)
                throw new IOException("R2 requires ACGTN bases and Phred scores from 0 to 93");
        }
    }

    private static String tag(SAMRecord r, String key) throws IOException {
        if (r.getAttribute(key) instanceof String value && !value.isEmpty()) return value;
        throw new IOException("Missing or invalid " + key + " tag. Supply the original tagged 10x BAM");
    }

    private static int checkPair(SAMRecord r, String seqTag, String qualTag) throws IOException {
        // The converter tolerates a missing final tag, which can silently truncate R1 or the index.
        String bases = tag(r, seqTag), qualities = tag(r, qualTag);
        if (bases.length() != qualities.length())
            throw new IOException("Mismatched tag lengths for " + seqTag + " and " + qualTag);
        for (int i = 0; i < bases.length(); i++) {
            char q = qualities.charAt(i);
            if ("ACGTN".indexOf(bases.charAt(i)) < 0 || q < 33 || q > 126)
                throw new IOException("Expected ACGTN bases in " + seqTag + " and Phred+33 characters in " + qualTag);
        }
        return bases.length();
    }
}
