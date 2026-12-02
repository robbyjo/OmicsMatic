/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.AbstractSAMHeaderRecord;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordCoordinateComparator;
import htsjdk.samtools.ValidationStringency;
import java.io.File;
import java.io.IOException;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import static org.jlinalg.cli.FollowupSupport.hash;
import static org.jlinalg.cli.FollowupSupport.integer;

/** Coordinate merge via SAMtools with full-record and read-group provenance checks. */
final class SamCoordinateMerge {
    private SamCoordinateMerge() {}

    static void run(String samtools, Path list, Path directory, Map<String,String> options, int threads, int timeout,
                    Map<String,Object> session, Map<String,String> metrics,
                    Map<String,Object> manifest) throws Exception {
        var inputs = new ArrayList<Path>();
        var hashes = new LinkedHashMap<Path,String>();
        var lengths = new LinkedHashMap<String,Integer>();
        var provenance = new ArrayList<Map<String,Object>>();
        long count = 0;
        long unresolved = 0;
        BigInteger expected = BigInteger.ZERO;
        for (String line : Files.readAllLines(list, StandardCharsets.UTF_8)) {
            if (line.isBlank()) throw new IOException("Blank filename in " + list);
            Path input = list.getParent().resolve(line).normalize();
            String name = input.getFileName().toString().toLowerCase(Locale.ROOT);
            if (!(name.endsWith(".sam") || name.endsWith(".bam")) || !Files.isRegularFile(input))
                throw new IOException("Expected a local SAM or BAM file: " + input);
            inputs.add(input);
            String before = hash(input);
            hashes.putIfAbsent(input, before);
            Inspection inspection = inspect(input, lengths, false);
            provenance.add(Map.of("path", input.toString(), "sha256", before, "records", inspection.count));
            count = Math.addExact(count, inspection.count);
            unresolved = Math.addExact(unresolved, inspection.unresolved);
            expected = expected.add(inspection.fingerprint);
        }
        if (inputs.isEmpty()) throw new IOException("The alignment list is empty: " + list);
        session.put("input_alignments", provenance);
        Path normalized = directory.resolve("merge-inputs.txt");
        Files.write(normalized, inputs.stream().map(p -> p.toString().replace(File.separatorChar, '/')).toList(), StandardCharsets.UTF_8);
        Path output = directory.resolve("alignment.bam");
        var command = new ArrayList<>(List.of(samtools, "merge", "-@", Integer.toString(threads)));
        if (options.containsKey("seed")) command.addAll(List.of("-s", Integer.toString(integer(options, "seed", 0, 0, Integer.MAX_VALUE))));
        command.addAll(List.of("-b", normalized.toString(), "-o", output.toString()));
        HtsToolsCli.checked(command, directory, "merge", null, timeout, session);
        Inspection actual = inspect(output, lengths, true);
        if (actual.count != count || actual.unresolved != 0 || !actual.fingerprint.equals(expected))
            throw new IOException("Merged alignment records or their read group/program associations changed");
        for (var input : hashes.entrySet())
            if (!hash(input.getKey()).equals(input.getValue())) throw new IOException("Alignment changed during merge: " + input.getKey());
        metrics.put("input_files", Integer.toString(inputs.size()));
        metrics.put("input_records", Long.toString(count));
        metrics.put("output_records", Long.toString(actual.count));
        metrics.put("unresolved_input_rg_pg_tags", Long.toString(unresolved));
        manifest.put("record_sha256_multiset_sum_hex", expected.toString(16));
    }

    private record Inspection(long count, BigInteger fingerprint, long unresolved) {}

    private static Inspection inspect(Path file, Map<String,Integer> lengths, boolean output) throws Exception {
        var order = new SAMRecordCoordinateComparator();
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        long count = 0;
        long unresolved = 0;
        BigInteger fingerprint = BigInteger.ZERO;
        // The SAM specification makes SM optional on @RG. HTSJDK strict mode
        // rejects legitimate upstream fixtures with only an ID on those lines.
        try (var reader = HtsToolsCli.samFactory().validationStringency(ValidationStringency.SILENT).open(file)) {
            var header = reader.getFileHeader();
            var declared = header.getSortOrder();
            if (declared == SAMFileHeader.SortOrder.queryname || declared == SAMFileHeader.SortOrder.duplicate)
                throw new IOException("Coordinate merge cannot use the declared sort order in " + file);
            var sequences = header.getSequenceDictionary().getSequences();
            if (output && lengths.size() != sequences.size()) throw new IOException("Merged reference dictionary changed");
            for (var sequence : sequences) {
                String name = sequence.getSequenceName();
                Integer previous = output ? lengths.get(name) : lengths.putIfAbsent(name, sequence.getSequenceLength());
                if ((output && previous == null) || (previous != null && previous != sequence.getSequenceLength()))
                    throw new IOException("Conflicting reference dictionary for " + name + " in " + file);
            }
            // Upstream can rename colliding @RG and @PG IDs. Resolve each tag to its
            // header metadata before comparing complete record multisets across files.
            var programs = new HashMap<String,String>();
            var groups = new HashMap<String,String>();
            for (var pg : header.getProgramRecords()) {
                var chain = new ArrayList<Map<String,String>>();
                var visited = new java.util.HashSet<String>();
                for (var node = pg; node != null;) {
                    if (!visited.add(node.getId())) throw new IOException("Cycle in @PG header in " + file);
                    chain.add(attributes(node, Set.of("ID", "PP")));
                    String parent = node.getPreviousProgramGroupId();
                    if (parent == null) break;
                    node = header.getProgramRecord(parent);
                    if (node == null) throw new IOException("Missing @PG parent " + parent + " in " + file);
                }
                programs.put(pg.getId(), NextflowJson.json(chain));
            }
            for (var group : header.getReadGroups()) {
                var values = attributes(group, Set.of("ID", "PG"));
                String pg = group.getProgramGroup();
                if (pg != null && programs.containsKey(pg)) values.put("PG", programs.get(pg));
                groups.put(group.getId(), NextflowJson.json(values));
            }
            SAMRecord previous = null;
            for (var record : reader) {
                if (previous != null && order.fileOrderCompare(previous, record) > 0)
                    throw new IOException("Alignment order decreases in " + file + " at " + record.getReadName() + ". Check dictionary order and coordinate-sort the inputs.");
                previous = record;
                unresolved += fingerprintTag(record, "RG", groups, digest);
                unresolved += fingerprintTag(record, "PG", programs, digest);
                fingerprint = fingerprint.add(new BigInteger(1, digest.digest(record.getSAMString().getBytes(StandardCharsets.UTF_8))));
                count = Math.incrementExact(count);
            }
        }
        return new Inspection(count, fingerprint, unresolved);
    }

    private static Map<String,String> attributes(AbstractSAMHeaderRecord record, Set<String> omit) {
        var result = new TreeMap<String,String>();
        for (var entry : record.getAttributes()) if (!omit.contains(entry.getKey())) result.put(entry.getKey(), entry.getValue());
        return result;
    }

    private static int fingerprintTag(SAMRecord record, String tag, Map<String,String> metadata, MessageDigest digest) {
        String id = record.getStringAttribute(tag);
        int missing = 0;
        if (id != null) {
            String value = metadata.get(id);
            if (value == null) missing = 1;
            else digest.update(value.getBytes(StandardCharsets.UTF_8));
            record.setAttribute(tag, null);
        }
        digest.update((byte) 0);
        return missing;
    }
}
