/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMFileSpan;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.Set;

/** Single-movie PacBio BAM checks for raw subreads and unsplit, unmapped consensus reads. */
final class PacBioCcsBam {
    record Stats(String movie, String model, String version, long records, long molecules, long bases,
                 long hifi, long hifiBases, long passes, long minLength, long maxLength,
                 long minPasses, long maxPasses) {}

    private final boolean subreads;
    private final Set<String> groups = new HashSet<>();
    private String movie, model;
    private long records, molecules, bases, hifi, hifiBases, passes, minLength, maxLength, minPasses, maxPasses;
    private int lastHole = -1, lastEnd;
    // One 4 KiB page per occupied range of 32,768 nonnegative hole numbers. A high
    // first hole or a nonmonotone sequence of demultiplexed CCS reads is inexpensive.
    private final long[][] holes = new long[1 << 16][];

    private PacBioCcsBam(boolean subreads) {
        this.subreads = subreads;
    }

    static Stats inspect(Path bam, String edition, boolean subreads) throws IOException {
        return scan(bam, edition, subreads, null).result(subreads ? "-" : edition);
    }

    static PacBioCcsBam subreads(Path bam) throws IOException {
        return scan(bam, null, true, null);
    }

    Stats subreadStats() {
        return result("-");
    }

    Stats inspectProduct(Path bam) throws IOException {
        return scan(bam, "6.4.0", false, this).result("6.4.0");
    }

    private static PacBioCcsBam scan(Path bam, String edition, boolean subreads, PacBioCcsBam source) throws IOException {
        if (!subreads && (edition == null || !edition.matches("[0-9]+\\.[0-9]+\\.[0-9]+")))
            throw new IOException("Specify the expected CCS version.");
        try {
            if (BlockCompressedInputStream.checkTermination(bam)
                    != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
                throw new IOException("Missing BAM EOF marker. Restore the complete PacBio BAM.");
            // PacBio headers and tag conventions are checked explicitly below.
            var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                    .setUseAsyncIo(false).enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
            try (SamReader reader = factory.open(bam.toFile())) {
                if (reader.type() != SamReader.Type.BAM_TYPE)
                    throw new IOException("Supply a BGZF-compressed PacBio BAM.");
                verifyHeaderBlocks(bam, reader);
                var audit = new PacBioCcsBam(subreads);
                audit.header(reader.getFileHeader(), edition);
                for (var read : reader) {
                    audit.record(read);
                    if (source != null && !source.containsHole(audit.lastHole))
                        throw audit.invalid("CCS ZMW is absent from the supplied subreads.");
                }
                return audit;
            }
        } catch (RuntimeException malformed) {
            // Avoid echoing read names, sequences or sample tags in parser diagnostics.
            throw new IOException("Cannot decode PacBio BAM. Check BGZF integrity, header, records and tags.");
        }
    }

    // SamReaderFactory applies VALIDATE_CRC_CHECKSUMS after parsing the header. Recheck
    // only its initial blocks, including a possible shared header/first-record block.
    private static void verifyHeaderBlocks(Path bam, SamReader reader) throws IOException {
        long end = ((BAMFileSpan) reader.indexing().getFilePointerSpanningReads()).getFirstOffset();
        try (var input = new BlockCompressedInputStream(bam)) {
            input.setCheckCrcs(true);
            byte[] buffer = new byte[65536];
            do {
                if (input.read(buffer) < 1) throw new IOException("Truncated BAM header.");
            } while (input.getFilePointer() < end);
        }
    }

    private void header(SAMFileHeader header, String edition) throws IOException {
        String required = subreads ? "SUBREAD" : "CCS";
        for (var group : header.getReadGroups()) {
            String unit = group.getPlatformUnit(), pm = group.getPlatformModel();
            if (group.getId().isBlank() || !groups.add(group.getId()) || !"PACBIO".equals(group.getPlatform()))
                throw new IOException("Supply unique @RG IDs with PL:PACBIO.");
            if (unit == null || unit.isBlank() || unit.indexOf('/') >= 0 || unit.chars().anyMatch(Character::isWhitespace))
                throw new IOException("Supply a PacBio movie name in every @RG PU field.");
            if (!"SEQUELII".equals(pm) && (subreads || !"REVIO".equals(pm)))
                throw new IOException(subreads ? "Supply SEQUELII subreads." : "Expected SEQUELII or REVIO CCS reads.");
            if (movie != null && (!movie.equals(unit) || !model.equals(pm)))
                throw new IOException("Supply one PacBio movie and instrument model per BAM.");
            movie = unit;
            model = pm;
            int types = 0;
            if (group.getDescription() != null) {
                for (String field : group.getDescription().split(";")) {
                    if (field.startsWith("READTYPE=")) {
                        if (!field.equals("READTYPE=" + required)) throw wrongType(required);
                        types++;
                    }
                }
            }
            if (types != 1) throw wrongType(required);
        }
        if (groups.isEmpty()) throw new IOException("Missing PacBio @RG header.");
        if (subreads) return;
        boolean found = false;
        for (var pg : header.getProgramRecords()) {
            String name = pg.getProgramName();
            if (!("ccs".equals(name) || name == null && pg.getProgramGroupId().matches("ccs([.-].+)?"))) continue;
            String version = pg.getProgramVersion();
            if (version == null || !(version.equals(edition) || version.startsWith(edition + " ")))
                throw new IOException("CCS @PG VN differs from the expected version " + edition + ".");
            found = true;
        }
        if (!found) throw new IOException("Missing ccs program and version in BAM @PG.");
    }

    private static IOException wrongType(String expected) {
        return new IOException("Expected exactly one READTYPE=" + expected + " in each @RG DS.");
    }

    private IOException invalid(String problem) {
        return new IOException("PacBio BAM record " + records + ". " + problem);
    }

    private int tag(SAMRecord read, String key) throws IOException {
        Object value = read.getAttribute(key);
        if (value instanceof Byte || value instanceof Short || value instanceof Integer || value instanceof Long) {
            long n = ((Number) value).longValue();
            if (n >= 0 && n <= Integer.MAX_VALUE) return (int) n;
        }
        throw invalid("Expected nonnegative integer tag " + key + ".");
    }

    private int coordinate(String name, int start, int end) throws IOException {
        if (start < 0 || start >= end) throw invalid("Missing numeric field in QNAME.");
        int value = 0;
        for (int i = start; i < end; i++) {
            int digit = name.charAt(i) - '0';
            if (digit < 0 || digit > 9 || value > (Integer.MAX_VALUE - digit) / 10)
                throw invalid("Invalid ZMW number or interval in QNAME.");
            value = 10 * value + digit;
        }
        return value;
    }

    private boolean containsHole(int hole) {
        long[] page = holes[hole >>> 15];
        return page != null && (page[(hole >>> 6) & 511] & (1L << (hole & 63))) != 0;
    }

    private void startMolecule(int hole) throws IOException {
        int page = hole >>> 15;
        if (holes[page] == null) holes[page] = new long[512];
        int word = (hole >>> 6) & 511;
        long bit = 1L << (hole & 63);
        if ((holes[page][word] & bit) != 0)
            throw invalid(subreads ? "Keep each ZMW's subreads together." : "Duplicate CCS read for one ZMW.");
        holes[page][word] |= bit;
        molecules++;
        lastHole = hole;
        lastEnd = 0;
    }

    private void record(SAMRecord read) throws IOException {
        records++;
        if ((read.getFlags() & ~(0x200 | 0x400)) != 4 || read.getReferenceIndex() != -1
                || read.getMateReferenceIndex() != -1 || read.getAlignmentStart() != 0
                || read.getMateAlignmentStart() != 0 || read.getInferredInsertSize() != 0
                || !read.getCigar().isEmpty() || (read.getMappingQuality() != 0 && read.getMappingQuality() != 255))
            throw invalid("Supply unpaired unmapped reads with no alignment or mate coordinates.");
        if (!(read.getAttribute("RG") instanceof String rg) || !groups.contains(rg))
            throw invalid("Expected an RG:Z tag matching a PacBio read group.");
        int length = read.getReadLength();
        byte[] qualities = read.getBaseQualities();
        if (length == 0 || qualities.length != 0 && qualities.length != length)
            throw invalid("Check sequence and base quality lengths.");
        for (byte q : qualities)
            if (q < 0 || q > 93) throw invalid("Invalid base quality. Supply Phred 0 to 93.");
        String name = read.getReadName();
        if (!name.startsWith(movie) || name.indexOf('/') != movie.length())
            throw invalid("QNAME movie differs from the read group PU.");
        int slash = name.indexOf('/', movie.length() + 1);
        int hole = coordinate(name, movie.length() + 1, slash);
        if (tag(read, "zm") != hole) throw invalid("zm does not match the QNAME ZMW.");
        if (!subreads || hole != lastHole) startMolecule(hole);

        if (subreads) {
            int split = name.indexOf('_', slash + 1);
            int start = coordinate(name, slash + 1, split);
            int end = coordinate(name, split + 1, name.length());
            if (start != tag(read, "qs") || end != tag(read, "qe") || end - start != length)
                throw invalid("Expected movie/hole/start_end matching qs, qe and the sequence length.");
            if (start < lastEnd) throw invalid("Subread intervals overlap or are out of order within the ZMW.");
            lastEnd = end;
        } else {
            if (slash + 4 != name.length() || !name.endsWith("/ccs")) throw invalid("Expected movie/hole/ccs QNAME.");
            int np = tag(read, "np");
            if (np == 0) throw invalid("Supply a positive np pass count.");
            if (!(read.getAttribute("rq") instanceof Float rq) || !Float.isFinite(rq) || rq < 0 || rq > 1)
                throw invalid("Supply a finite rq:f read accuracy in [0,1].");
            if (rq >= 0.99f) {
                hifi++;
                hifiBases += length;
            }
            passes += np;
            if (minPasses == 0 || np < minPasses) minPasses = np;
            maxPasses = Math.max(maxPasses, np);
        }
        bases += length;
        if (minLength == 0 || length < minLength) minLength = length;
        maxLength = Math.max(maxLength, length);
    }

    private Stats result(String version) {
        return new Stats(movie, model, version, records, molecules, bases, hifi, hifiBases, passes,
                minLength, maxLength, minPasses, maxPasses);
    }
}
