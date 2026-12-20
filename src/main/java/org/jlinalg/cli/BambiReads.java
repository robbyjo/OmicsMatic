/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CRAMFileWriter;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.cram.build.CramIO;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.ByteBuffer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Reference-free decode of name-grouped, unplaced i2b-style human reads. */
final class BambiReads {
    private static final List<String> TAGS = List.of("BC", "QT");

    private BambiReads() {}

    record Stats(long records, long templates, Map<String, Long> assigned) {
        Stats {
            assigned = Collections.unmodifiableMap(new LinkedHashMap<>(assigned));
        }
    }

    // Never use HTSJDK's default reference lookup, including during output validation.
    private static final CRAMReferenceSource UNPLACED = new CRAMReferenceSource() {
        @Override public byte[] getReferenceBases(SAMSequenceRecord contig, boolean variants) {
            throw new IllegalStateException("Unexpected reference request for unplaced reads.");
        }
        @Override public byte[] getReferenceBasesByRegion(SAMSequenceRecord contig, int start, int length) {
            throw new IllegalStateException("Unexpected aligned region in unplaced reads.");
        }
    };

    private static SamReader open(InputStream stream) {
        return SamReaderFactory.makeDefault().referenceSource(UNPLACED).setUseAsyncIo(false)
                .validationStringency(ValidationStringency.STRICT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS)
                .open(SamInputResource.of(stream));
    }

    static Stats preflight(Path input, BambiBarcode barcodes, List<String> warnings) throws IOException {
        return decode(input, null, barcodes, warnings);
    }

    static Stats process(Path input, Path output, BambiBarcode barcodes, List<String> warnings) throws IOException {
        OutputStream stream = Files.newOutputStream(output, StandardOpenOption.CREATE_NEW);
        try (stream) {
            return decode(input, stream, barcodes, warnings);
        } catch (IOException | RuntimeException ex) {
            try { Files.deleteIfExists(output); } catch (IOException failure) { ex.addSuppressed(failure); }
            throw ex;
        }
    }

    private static Stats decode(Path input, OutputStream stream, BambiBarcode barcodes, List<String> warnings)
            throws IOException {
        try (var bytes = Files.newInputStream(input); var reader = open(bytes)) {
            if (reader.type() == SamReader.Type.BAM_TYPE) {
                if (BlockCompressedInputStream.checkTermination(input)
                        != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
                    throw new IOException("Missing BAM EOF marker. Restore a complete name-grouped BAM.");
            } else if (reader.type() != SamReader.Type.SAM_TYPE) {
                throw new IOException("Supply unplaced reads as SAM or BAM.");
            }
            SAMFileHeader header = expandedHeader(reader.getFileHeader(), barcodes);
            try (var writer = stream == null ? null :
                    new CRAMFileWriter(stream, null, true, UNPLACED, header, "bambi-decode")) {
                var names = barcodes.entries().stream().map(BambiBarcode.Entry::name).toList();
                Stats stats = scan(reader, names, barcodes, writer);
                warnings.add("Keep each QNAME together and unique to one template. "
                        + "Streaming checks adjacent reads only and cannot detect later reuse of a QNAME.");
                long unmatched = stats.assigned().get("0");
                if (unmatched > 0) warnings.add(unmatched + " templates assigned to #0. "
                        + "Check the barcode sheet, tag orientation and mismatch thresholds.");
                return stats;
            }
        } catch (RuntimeException ex) {
            // HTSJDK parsing exceptions can include complete read records.
            throw new IOException("Could not decode the reads. Check SAM/BAM integrity, headers, tags and output space.");
        }
    }

    private static SAMFileHeader expandedHeader(SAMFileHeader input, BambiBarcode barcodes) throws IOException {
        if (input.getReadGroups().isEmpty()) throw new IOException("Supply an @RG header with ID and SM.");
        var groups = new ArrayList<SAMReadGroupRecord>();
        var ids = new HashSet<String>();
        for (var original : input.getReadGroups()) {
            if (original.getId().isBlank() || original.getSample() == null || original.getSample().isBlank())
                throw new IOException("Every input read group needs a nonempty ID and SM.");
            for (var entry : barcodes.entries()) {
                String id = entry.readGroup(original.getId());
                if (!ids.add(id)) throw new IOException("Provide unique @RG IDs and barcode names.");
                var group = new SAMReadGroupRecord(id, original);
                if (original.getPlatformUnit() != null)
                    group.setPlatformUnit(entry.readGroup(original.getPlatformUnit()));
                if (entry.assigned()) {
                    // decode.c only replaces fields that exist. Empty replacements would invalidate @RG.
                    if (entry.sample().isBlank() || original.getLibrary() != null && entry.library().isBlank()
                            || original.getDescription() != null && entry.description().isBlank())
                        throw new IOException("Supply barcode sample, library and description values for existing "
                                + "@RG SM, LB and DS fields. Use the full five-column barcode sheet.");
                    group.setSample(entry.sample());
                    if (original.getLibrary() != null) group.setLibrary(entry.library());
                    if (original.getDescription() != null) group.setDescription(entry.description());
                }
                groups.add(group);
            }
        }
        SAMFileHeader output = input.clone();
        output.setReadGroups(groups);
        output.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        output.setAttribute("SS", (String) null);
        output.setGroupOrder(SAMFileHeader.GroupOrder.query);
        output.createProgramRecord().setProgramName("OmicsMatic bambi decode");
        return output;
    }

    private static String validate(SAMRecord read, long n) throws IOException {
        // i2b emits only unpaired, read 1 and read 2 unplaced flags, optionally QC-failed.
        int flags = read.getFlags() & ~(0x200 | 0x400);
        if ((flags != 4 && flags != 77 && flags != 141)
                || read.getReferenceIndex() != -1 || read.getMateReferenceIndex() != -1
                || read.getAlignmentStart() != 0 || read.getMateAlignmentStart() != 0
                || read.getMappingQuality() != 0 || read.getInferredInsertSize() != 0
                || !read.getCigar().isEmpty() || read.hasAttribute("NM") || read.hasAttribute("MD"))
            throw new IOException("Record " + n + " must be a primary unplaced single or paired read. "
                    + "Use unmapped prealignment SAM/BAM with no coordinates, CIGAR, NM or MD.");
        String name = read.getReadName();
        if (name == null || name.isEmpty() || name.length() > 254 || name.equals("*"))
            throw new IOException("Supply a valid QNAME at record " + n + ".");
        for (int i = 0; i < name.length(); i++) {
            char c = name.charAt(i);
            if (c < 33 || c > 126 || c == '@') throw new IOException("Invalid QNAME at record " + n + ".");
        }
        byte[] bases = read.getReadBases(), quals = read.getBaseQualities();
        if (bases.length == 0 || bases.length != quals.length)
            throw new IOException("Supply sequence and full base qualities at record " + n + ".");
        for (int i = 0; i < bases.length; i++) {
            if ("ACGTN".indexOf(bases[i]) < 0 || quals[i] < 0 || quals[i] > 93)
                throw new IOException("Supply A/C/G/T/N and Phred 0 to 93 at record " + n + ".");
        }
        if (!(read.getAttribute("RG") instanceof String rg) || read.getHeader().getReadGroup(rg) == null)
            throw new IOException("Record " + n + " needs an RG:Z tag matching a declared read group.");
        for (String tag : TAGS) {
            Object value = read.getAttribute(tag);
            if (value != null && (!(value instanceof String s) || s.isEmpty()))
                throw new IOException("Expected nonempty BC:Z and QT:Z strings when present at record " + n + ".");
        }
        return rg;
    }

    // The same bounded scan checks name groups during preflight, conversion and CRAM readback.
    // A null decoder means read back existing assignments instead of calling the barcode matcher.
    private static Stats scan(SamReader reader, Iterable<String> names, BambiBarcode decoder, CRAMFileWriter writer)
            throws IOException {
        Map<String, Long> counts = new LinkedHashMap<>();
        for (String name : names) counts.put(name, 0L);
        long records = 0, templates = 0;
        String previous = null;
        try (var it = reader.iterator()) {
            while (it.hasNext()) {
                SAMRecord first = it.next(), second = null;
                String group = validate(first, ++records);
                String name = first.getReadName();
                if (name.equals(previous))
                    throw new IOException("Too many adjacent records for one QNAME at record " + records + ".");
                previous = name;
                if (first.getReadPairedFlag()) {
                    if (!it.hasNext()) throw new IOException("Missing final mate. Supply complete name-grouped pairs.");
                    second = it.next();
                    String mateGroup = validate(second, ++records);
                    if (!name.equals(second.getReadName()) || !second.getReadPairedFlag()
                            || first.getFirstOfPairFlag() == second.getFirstOfPairFlag() || !group.equals(mateGroup))
                        throw new IOException("Expected adjacent R1/R2 mates with the same QNAME and RG at record "
                                + records + ".");
                }
                // Only QT from the first record carrying BC affects the template decision.
                String bc = first.getStringAttribute("BC");
                String mateBc = second == null ? null : second.getStringAttribute("BC");
                if (bc == null && mateBc == null)
                    throw new IOException("Supply a BC:Z tag on at least one read of template " + (templates + 1) + ".");
                if (bc != null && mateBc != null && !bc.equals(mateBc))
                    throw new IOException("Conflicting BC tags on mates of template " + (templates + 1) + ".");
                String assigned;
                if (decoder == null) {
                    assigned = suffix(group, counts);
                } else {
                    String qt = (bc == null ? second : first).getStringAttribute("QT");
                    var entry = decoder.decode(bc == null ? mateBc : bc, qt).entry();
                    assigned = entry.name();
                    if (writer != null) {
                        String target = entry.readGroup(group);
                        first.setAttribute("RG", target);
                        writer.addAlignment(first);
                        if (second != null) {
                            second.setAttribute("RG", target);
                            writer.addAlignment(second);
                        }
                    }
                }
                counts.merge(assigned, 1L, Long::sum);
                templates++;
            }
        }
        if (templates == 0) throw new IOException("Supply at least one tagged read template.");
        return new Stats(records, templates, counts);
    }

    private static String suffix(String rg, Map<String, Long> expected) throws IOException {
        int delimiter = rg.lastIndexOf('#');
        String name = rg.substring(delimiter + 1);
        if (delimiter <= 0 || !expected.containsKey(name))
            throw new IOException("Unexpected barcode suffix on CRAM read group. Check decode settings.");
        return name;
    }

    static void verify(Path output, Stats expected) throws IOException {
        try {
            checkEof(output);
            try (var bytes = Files.newInputStream(output); var reader = open(bytes)) {
                if (reader.type() != SamReader.Type.CRAM_TYPE) throw new IOException("Expected CRAM output.");
                var names = new HashSet<String>();
                for (var group : reader.getFileHeader().getReadGroups())
                    names.add(suffix(group.getId(), expected.assigned()));
                if (!names.equals(expected.assigned().keySet()))
                    throw new IOException("CRAM header lacks expected barcode read groups.");
                Stats observed = scan(reader, expected.assigned().keySet(), null, null);
                if (!observed.equals(expected))
                    throw new IOException("CRAM record, template or barcode assignment counts differ from preflight.");
            }
        } catch (RuntimeException ex) {
            throw new IOException("Cannot validate CRAM. Check file integrity, unmapped records and read groups.");
        }
    }

    private static void checkEof(Path path) throws IOException {
        var marker = new ByteArrayOutputStream();
        try (var input = Files.newInputStream(path)) {
            CramIO.writeCramEOF(CramIO.readCramHeader(input).getCRAMVersion(), marker);
        }
        try (var file = Files.newByteChannel(path)) {
            if (marker.size() == 0 || file.size() < marker.size()) throw new IOException("Incomplete CRAM file.");
            file.position(file.size() - marker.size());
            var tail = ByteBuffer.allocate(marker.size());
            while (tail.hasRemaining() && file.read(tail) > 0) { /* short reads */ }
            if (tail.hasRemaining() || !Arrays.equals(marker.toByteArray(), tail.array()))
                throw new IOException("Missing CRAM EOF marker. Restore or regenerate a complete CRAM.");
        }
    }
}
