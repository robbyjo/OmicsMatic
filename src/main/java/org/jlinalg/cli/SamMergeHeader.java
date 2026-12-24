/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.IOException;
import java.util.*;

/**
 * Coordinate merge with the default distinct RG/PG policy of SAMtools 1.24
 * (bam_sort.c, dc71c7274044d1050ccb64901731373ec7e915b6). Each occurrence
 * of an input has its own translation, even if the same file occurs twice.
 */
final class SamMergeHeader {
    private SamMergeHeader() {}

    record Plan(SAMFileHeader header, List<Map<String,String>> groups,
                List<Map<String,String>> programs, List<String> warnings) {}

    static Plan combine(List<SAMFileHeader> headers, int seed) throws IOException {
        if (headers.isEmpty()) throw new IOException("Supply at least one alignment header");
        if (seed < 0) throw new IOException("Specify a nonnegative merge seed");
        var result = new SAMFileHeader();
        var groups = new ArrayList<Map<String,String>>();
        var programs = new ArrayList<Map<String,String>>();
        var groupIds = new HashSet<String>();
        var programIds = new HashSet<String>();
        var warnings = new ArrayList<String>();
        var suffixes = new Suffixes(seed);

        for (int i = 0; i < headers.size(); i++) {
            SAMFileHeader h = headers.get(i);
            String source = "input " + (i + 1);
            if (h.getSortOrder() == SAMFileHeader.SortOrder.queryname
                    || h.getSortOrder() == SAMFileHeader.SortOrder.duplicate)
                throw new IOException("Incompatible sort declaration in " + source + ". Coordinate-sort the input");
            if (i == 0) {
                for (var field : h.getAttributes()) {
                    // A merge may interleave records with tied coordinates.
                    if (!Set.of("SO", "GO", "SS").contains(field.getKey()))
                        result.setAttribute(field.getKey(), field.getValue());
                }
                result.setSortOrder(SAMFileHeader.SortOrder.coordinate);
            }
            mergeSequences(h, result, source);

            // The ID namespaces are independent but consume a shared sequence of suffixes.
            var rg = new LinkedHashMap<String,String>();
            var pg = new LinkedHashMap<String,String>();
            for (var record : h.getReadGroups())
                assign(record.getId(), rg, groupIds, suffixes, "@RG", source);
            for (var record : h.getProgramRecords())
                assign(record.getId(), pg, programIds, suffixes, "@PG", source);
            checkParents(h, pg, source);

            for (var record : h.getReadGroups()) {
                var copy = new SAMReadGroupRecord(rg.get(record.getId()), record);
                String program = record.getProgramGroup();
                if (program != null) {
                    if (pg.containsKey(program)) copy.setProgramGroup(pg.get(program));
                    else {
                        // Do not let an unrelated program in a different input acquire this group.
                        copy.setProgramGroup(null);
                        warnings.add("Removed undefined PG " + program + " from @RG " + copy.getId()
                                + " in " + source + ". Check the source header before using program provenance.");
                    }
                }
                result.addReadGroup(copy);
            }
            for (var record : h.getProgramRecords()) {
                var copy = new SAMProgramRecord(pg.get(record.getId()), record);
                String parent = record.getPreviousProgramGroupId();
                if (parent != null) copy.setPreviousProgramGroupId(pg.get(parent));
                result.addProgramRecord(copy);
            }
            for (String comment : h.getComments()) result.addComment(comment);
            groups.add(Collections.unmodifiableMap(rg));
            programs.add(Collections.unmodifiableMap(pg));
        }
        return new Plan(result, List.copyOf(groups), List.copyOf(programs), List.copyOf(warnings));
    }

    private static void mergeSequences(SAMFileHeader input, SAMFileHeader result, String source) throws IOException {
        int previous = -1;
        for (SAMSequenceRecord sequence : input.getSequenceDictionary().getSequences()) {
            String name = sequence.getSequenceName();
            if (sequence.getSequenceLength() <= 0)
                throw new IOException("Invalid @SQ length for " + name + " in " + source);
            SAMSequenceRecord known = result.getSequence(name);
            if (known == null) {
                // HTSJDK assigns a new index. Leave the input dictionary intact for decoding.
                known = sequence.clone();
                try { result.addSequence(known); }
                catch (IllegalArgumentException e) {
                    throw new IOException("Conflicting @SQ name or alias for " + name + " in " + source, e);
                }
            } else if (!known.getSequenceName().equals(name)
                    || known.getSequenceLength() != sequence.getSequenceLength()) {
                throw new IOException("Conflicting reference dictionary for " + name + " in " + source);
            }
            if (known.getSequenceIndex() <= previous)
                throw new IOException("Duplicate or incompatible @SQ order at " + name + " in " + source
                        + ". Use a common reference dictionary and coordinate-sort the inputs");
            previous = known.getSequenceIndex();
        }
    }

    private static void checkParents(SAMFileHeader header, Map<String,String> ids, String source) throws IOException {
        var parents = new HashMap<String,String>();
        for (var record : header.getProgramRecords()) {
            String parent = record.getPreviousProgramGroupId();
            if (parent == null) continue;
            if (!ids.containsKey(parent))
                throw new IOException("Missing @PG parent " + parent + " for " + record.getId() + " in " + source);
            parents.put(record.getId(), parent);
        }
        // Resolve forward references, checking long shared chains only once.
        var checked = new HashSet<String>();
        for (String id : parents.keySet()) {
            if (checked.contains(id)) continue;
            var chain = new HashSet<String>();
            for (String p = id; p != null && !checked.contains(p); p = parents.get(p)) {
                if (!chain.add(p)) throw new IOException("Cycle in @PG chain at " + p + " in " + source);
            }
            checked.addAll(chain);
        }
    }

    private static void assign(String id, Map<String,String> mapping, Set<String> assigned,
                               Suffixes suffixes, String type, String source) throws IOException {
        if (id == null || id.isBlank() || mapping.containsKey(id))
            throw new IOException("Empty or duplicate " + type + " ID in " + source + ". Restore unique IDs in the source header");
        String merged = id;
        while (!assigned.add(merged)) merged = id + "-" + suffixes.next();
        mapping.put(id, merged);
    }

    /** POSIX srand48/lrand48 sequence used by HTSlib on all supported platforms. */
    private static final class Suffixes {
        private long state;
        Suffixes(int seed) { state = ((long) seed << 16) | 0x330EL; }
        String next() {
            state = (state * 0x5DEECE66DL + 11) & 0xFFFFFFFFFFFFL;
            return HexFormat.of().withUpperCase().toHexDigits((int) (state >>> 17));
        }
    }
}
