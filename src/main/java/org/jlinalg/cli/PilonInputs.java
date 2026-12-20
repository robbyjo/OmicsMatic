/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamFiles;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Matches each aligned library to the assembly supplied to this Pilon round. */
final class PilonInputs {
    record Sequence(long length, String md5) {}
    record Library(String type, Path bam) {}
    static final List<String> TYPES = List.of("bam", "frags", "jumps", "unpaired");

    private static final java.util.regex.Pattern BASES = java.util.regex.Pattern.compile("[ACGTRYSWKMBDHVN]+");

    private PilonInputs() {}

    static Path file(String name, String purpose) throws IOException {
        Path path = Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path) || Files.size(path) == 0)
            throw new VariantScoreAnalysis.Unavailable("Restore the readable nonempty " + purpose + " at " + path);
        return path;
    }

    static Map<String,Sequence> fasta(Path path) throws IOException {
        Map<String,Sequence> records = new LinkedHashMap<>();
        final MessageDigest md5;
        try { md5 = MessageDigest.getInstance("MD5"); }
        catch (NoSuchAlgorithmException ex) { throw new AssertionError(ex); }
        try (var reader = FollowupSupport.textReader(path)) {
            String name = null;
            long length = 0;
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                if (line.startsWith(">")) {
                    if (name != null) finish(records, name, length, md5);
                    name = line.substring(1).strip().split("\\s+", 2)[0];
                    length = 0;
                    continue;
                }
                String bases = line.toUpperCase(Locale.ROOT);
                if (name == null || !BASES.matcher(bases).matches())
                    throw new IOException("Expected DNA FASTA with IUPAC nucleotide symbols at " + path);
                md5.update(bases.getBytes(StandardCharsets.US_ASCII));
                length += bases.length();
            }
            if (name != null) finish(records, name, length, md5);
        }
        if (records.isEmpty()) throw new IOException("Assembly FASTA has no sequence records");
        return records;
    }

    private static void finish(Map<String,Sequence> records, String name, long length, MessageDigest digest) throws IOException {
        if (name.isEmpty() || length == 0)
            throw new IOException("The assembly contains a missing contig identifier or an empty contig");
        if (records.putIfAbsent(name, new Sequence(length,HexFormat.of().formatHex(digest.digest()))) != null)
            throw new IOException("Duplicate assembly contig ID " + name);
    }

    static List<Library> libraries(Map<String,String> opts) throws IOException {
        List<Library> result = new ArrayList<>();
        for (String type : TYPES) {
            if (opts.containsKey(type)) result.add(new Library(type,file(opts.get(type), type + " BAM")));
        }
        if (opts.containsKey("libraries")) {
            Path list = file(opts.get("libraries"), "BAM library TSV");
            try (var in = FollowupSupport.textReader(list)) {
                if (!"type\tbam".equals(in.readLine())) throw new IOException("Expected library TSV header type<TAB>bam");
                for (String line; (line = in.readLine()) != null;) {
                    String[] row = line.split("\t",-1);
                    if (row.length != 2 || !TYPES.contains(row[0]) || row[1].isBlank())
                        throw new IOException("Supply one bam, frags, jumps or unpaired library and path per TSV row");
                    result.add(new Library(row[0],file(list.getParent().resolve(row[1]).toString(), "aligned BAM")));
                }
            }
        }
        if (result.isEmpty()) throw new IOException("Supply --frags, --jumps, --unpaired, --bam or --libraries");
        Set<Path> seen = new HashSet<>();
        for (Library lib : result)
            if (!seen.add(lib.bam().toRealPath())) throw new IOException("Duplicate alignment library " + lib.bam());
        return result;
    }

    static Map<String,Object> audit(Library lib, Map<String,Sequence> sequences, List<String> warnings) throws IOException {
        Path bam = lib.bam();
        Path index = SamFiles.findIndex(bam);
        if (index == null || !index.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".bai")
                || !Files.isRegularFile(index) || Files.size(index) == 0)
            throw new VariantScoreAnalysis.Unavailable("Pilon 1.22 needs an adjacent readable BAI. Run samtools index -b " + bam);
        if (Files.getLastModifiedTime(index).compareTo(Files.getLastModifiedTime(bam)) < 0)
            warnings.add("BAI is older than " + bam.getFileName() + ". Rebuild it if the BAM has changed.");
        int hashes = 0;
        boolean found = false;
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam)) {
            var header = reader.getFileHeader();
            if (!reader.type().equals(htsjdk.samtools.SamReader.Type.BAM_TYPE) || !reader.hasIndex()
                    || header.getSortOrder() != SAMFileHeader.SortOrder.coordinate)
                throw new IOException("Supply a coordinate-sorted, indexed BAM. Use samtools sort and index if needed");
            var refs = header.getSequenceDictionary().getSequences();
            if (refs.size() != sequences.size()) throw new IOException("BAM contig count differs from the assembly. Remap to this round's FASTA");
            Set<String> seen = new HashSet<>();
            for (SAMSequenceRecord ref : refs) {
                String id = ref.getSequenceName();
                Sequence seq = sequences.get(id);
                if (!seen.add(id) || seq == null || seq.length() != ref.getSequenceLength())
                    throw new IOException("BAM reference " + id + " differs in identifier or length. Remap to this round's FASTA");
                if (ref.getMd5() != null) {
                    if (!seq.md5().equalsIgnoreCase(ref.getMd5()))
                        throw new IOException("BAM @SQ M5 differs from the assembly for " + id + ". Remap to this round's FASTA");
                    hashes++;
                }
                if (!found) {
                    try (var it = reader.query(id,1,ref.getSequenceLength(),false)) { found = it.hasNext(); }
                }
            }
        }
        if (!found) throw new VariantScoreAnalysis.Unavailable("No mapped reads in " + bam + ". Supply alignments from the current assembly");
        if (hashes < sequences.size())
            warnings.add(bam.getFileName() + " has reference checksums for " + hashes + "/" + sequences.size()
                    + " contigs. Names and lengths match. Align the original reads to the exact input FASTA for each round.");
        Map<String,Object> result = new LinkedHashMap<>();
        result.put("type",lib.type()); result.put("path",bam.toString()); result.put("bam_sha256",FollowupSupport.hash(bam));
        result.put("bai",index.toString()); result.put("bai_sha256",FollowupSupport.hash(index));
        result.put("reference_sequences",sequences.size()); result.put("matched_M5",hashes);
        return result;
    }
}
