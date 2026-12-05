/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.reference.FastaSequenceIndex;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.nio.file.attribute.FileTime;
import java.util.*;
import org.jlinalg.sequence.FastaIndexes;

/** Checks supplied coordinates, index compatibility and the original VCF without rewriting records. */
final class VarDictFiles {
    private VarDictFiles() {}

    static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String action) { super(action); }
    }

    static Path readable(Path input, String description) throws IOException {
        Path path = input.toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
            throw new Missing("Supply a readable " + description + " at " + path);
        }
        return path;
    }

    record Stamp(long bytes, FileTime modified, Object key) {
        static Stamp of(Path path) throws IOException {
            BasicFileAttributes attrs = Files.readAttributes(path, BasicFileAttributes.class);
            return new Stamp(attrs.size(), attrs.lastModifiedTime(), attrs.fileKey());
        }
    }

    record Alignment(Path bam, Path index) {
        static Alignment from(Path bam) throws IOException {
            String path = bam.toString();
            if (!path.toLowerCase(Locale.ROOT).endsWith(".bam")) {
                throw new IOException("Supply a local, coordinate-sorted .bam file.");
            }
            if (path.indexOf('|') >= 0 || path.indexOf(':', System.getProperty("os.name").startsWith("Windows") ? 2 : 0) >= 0) {
                throw new IOException("VarDict reserves | and : in BAM paths. Supply an unambiguous local path.");
            }
            Path first = Path.of(path.substring(0, path.length() - 4) + ".bai");
            Path second = Path.of(path + ".bai");
            if (Files.isRegularFile(first) && Files.isRegularFile(second) && Files.mismatch(first, second) != -1) {
                throw new IOException("The .bai and .bam.bai copies differ. Supply one index matching the BAM.");
            }
            return new Alignment(bam, readable(Files.exists(first) ? first : second, "adjacent BAM index (.bai or .bam.bai)"));
        }

        void validate(Map<String, Integer> reference, Set<String> targets) throws IOException {
            try (SamReader reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.LENIENT)
                    .open(SamInputResource.of(bam.toFile()).index(index.toFile()))) {
                if (reader.type() != SamReader.Type.BAM_TYPE || !reader.hasIndex()
                        || reader.getFileHeader().getSortOrder() != SAMFileHeader.SortOrder.coordinate) {
                    throw new IOException("Supply a coordinate-sorted, indexed BAM for " + bam);
                }
                var dictionary = reader.getFileHeader().getSequenceDictionary();
                var bai = reader.indexing().getIndex();
                for (String contig : targets) {
                    var entry = dictionary.getSequence(contig);
                    if (entry == null || entry.getSequenceLength() != reference.get(contig)) {
                        throw new IOException("BED target " + contig + " differs between the FASTA and BAM dictionary in " + bam);
                    }
                    // An absent BAI bin is valid for uncovered contigs.
                    bai.getSpanOverlapping(entry.getSequenceIndex(), 1, 1);
                }
            } catch (RuntimeException e) {
                throw new IOException("Cannot read the BAM header/index. Regenerate the index for " + bam, e);
            }
        }
    }

    static Map<String, Integer> reference(Path fasta, Path fai) throws IOException {
        FastaSequenceIndex verified = FastaIndexes.verified(fasta, fai);
        Map<String, Integer> lengths = new LinkedHashMap<>();
        for (var entry : verified) {
            if (entry.getSize() > Integer.MAX_VALUE) {
                throw new IOException("Reference contig exceeds the original caller's integer coordinate range: " + entry.getContig());
            }
            lengths.put(entry.getContig(), (int) entry.getSize());
        }
        return lengths;
    }

    record Targets(long intervals, Set<String> contigs) {}

    static Targets bed(Path bed, boolean amplicon, Map<String, Integer> reference) throws IOException {
        Set<String> contigs = new LinkedHashSet<>();
        long count = 0, lineNumber = 0;
        try (BufferedReader reader = Files.newBufferedReader(bed)) {
            for (String line; (line = reader.readLine()) != null;) {
                lineNumber++;
                if (line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] row = line.split("\t", -1);
                int expected = amplicon ? 8 : 4;
                if (row.length != expected) throw new IOException("BED line " + lineNumber + " requires " + expected + " tab-separated columns.");
                Integer length = reference.get(row[0]);
                if (length == null) throw new IOException("BED contig absent from the reference at line " + lineNumber + ": " + row[0]);
                // The R scripts parse target labels with read.table; quotes can silently merge rows.
                if (row[3].isBlank() || row[3].chars().anyMatch(c -> c == '\'' || c == '"' || c == '#' || c < 32)) {
                    throw new IOException("Supply a nonempty target label without quotes, #, or control characters at BED line " + lineNumber);
                }
                int start = coordinate(row[1], lineNumber), end = coordinate(row[2], lineNumber);
                if (start < 0 || end <= start || end > length) throw new IOException("Invalid zero-based half-open interval at BED line " + lineNumber);
                if (amplicon) {
                    int innerStart = coordinate(row[6], lineNumber), innerEnd = coordinate(row[7], lineNumber);
                    if (innerStart < start || innerEnd > end || innerEnd <= innerStart) {
                        throw new IOException("Amplicon insert interval must lie within its outer interval at BED line " + lineNumber);
                    }
                }
                contigs.add(row[0]);
                count++;
            }
        }
        if (count == 0) throw new IOException("BED has no usable target intervals.");
        return new Targets(count, contigs);
    }

    private static int coordinate(String field, long lineNumber) throws IOException {
        try { return Integer.parseInt(field); }
        catch (NumberFormatException e) { throw new IOException("Expected an integer coordinate at BED line " + lineNumber, e); }
    }

    static long validateVcf(Path vcf, List<String> samples, Map<String, Integer> reference) throws IOException {
        List<String> expected = new ArrayList<>(List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT"));
        expected.addAll(samples);
        long rows = 0;
        try (var in = Files.newBufferedReader(vcf)) {
            if (!"##fileformat=VCFv4.2".equals(in.readLine())) throw new IOException("Missing the original VCFv4.2 header.");
            String header = in.readLine();
            while (header != null && header.startsWith("##")) header = in.readLine();
            if (!String.join("\t", expected).equals(header)) throw new IOException("Unexpected original VCF sample order or header.");
            for (String line; (line = in.readLine()) != null;) {
                if (line.isEmpty() || line.charAt(0) == '#' || line.chars().filter(c -> c == '\t').count() != expected.size() - 1L) {
                    throw new IOException("Malformed original VCF row " + (rows + 1));
                }
                rows++;
            }
        }
        long decoded = 0;
        try (VCFFileReader reader = new VCFFileReader(vcf, false); var variants = reader.iterator()) {
            while (variants.hasNext()) {
                var variant = variants.next();
                var length = reference.get(variant.getContig());
                if (length == null || variant.getStart() < 1 || variant.getStart() > length) {
                    throw new IOException("Original VCF position falls outside the reference: " + variant.getContig() + ":" + variant.getStart());
                }
                if (variant.getGenotypes().size() != samples.size()) throw new IOException("Original VCF genotype population changed.");
                for (String sample : samples) variant.getGenotype(sample).getAlleles();
                decoded++;
            }
        } catch (RuntimeException e) {
            throw new IOException("Cannot decode the complete original VCF: " + e.getMessage(), e);
        }
        if (decoded != rows) throw new IOException("Original VCF record count differs between full text and decoded records.");
        return rows;
    }
}
