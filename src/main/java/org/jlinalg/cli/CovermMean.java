/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Genome means from coordinate-sorted BAM. Only the current contig needs a bit per base. */
final class CovermMean {
    private CovermMean() {}

    record Options(Map<String,String> definition, String separator, int exclude, float minimum,
                   boolean properOnly) {}

    static final class Genome {
        int references, observed;
        long reads, denominator, covered, depthSum;

        float fraction() { return denominator == 0 ? 0 : (float) covered / (float) denominator; }
        float mean(float minimum) {
            if (denominator == 0 || fraction() < minimum) return 0;
            return (float) depthSum / (float) denominator;
        }
        String status(float minimum) {
            if (references == 0) return "absent_from_header";
            if (denominator == 0) return "no_eligible_bases";
            if (reads == 0) return "no_reads";
            if (fraction() < minimum) return "below_minimum";
            return "reported";
        }
    }

    static Map<String,String> definitions(Path file) throws IOException {
        var map = new LinkedHashMap<String,String>();
        try (var reader = Files.newBufferedReader(file)) {
            int line = 0;
            for (String row; (row = reader.readLine()) != null;) {
                line++;
                String[] fields = row.split("\t", -1);
                if (fields.length != 2 || fields[0].isBlank() || fields[1].isBlank())
                    throw new IOException("Expected genome and contig separated by one tab on line " + line);
                String genome = fields[0].strip();
                String contig = fields[1].strip().split("\\s+", 2)[0];
                String previous = map.putIfAbsent(contig, genome);
                if (previous != null && !previous.equals(genome))
                    throw new IOException("Conflicting genome assignments for " + contig);
            }
        }
        if (map.isEmpty()) throw new IOException("Empty genome definition");
        return map;
    }

    private static String group(String contig, Options options) throws IOException {
        if (options.definition != null) return options.definition.get(contig);
        if (options.separator == null) return "genome1";
        int end = contig.indexOf(options.separator);
        if (end <= 0) throw new IOException("Expected a genome prefix and separator in " + contig);
        return contig.substring(0, end);
    }

    static Map<String,Genome> calculate(Path bam, Options options, List<String> warnings) throws IOException {
        if (BlockCompressedInputStream.checkTermination(bam)
                != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Missing BAM BGZF terminator. Restore the complete file.");
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
        try (var stream = Files.newInputStream(bam); var reader = factory.open(SamInputResource.of(stream))) {
            if (reader.type() != SamReader.Type.BAM_TYPE) throw new IOException("Expected binary BAM input");
            var header = reader.getFileHeader();
            if (header.getSortOrder() != SAMFileHeader.SortOrder.coordinate)
                throw new IOException("Provide a coordinate-sorted BAM with @HD SO:coordinate");
            var dict = header.getSequenceDictionary();
            if (dict.isEmpty()) throw new IOException("BAM needs @SQ reference lengths");
            var groups = new LinkedHashMap<String,Genome>();
            if (options.definition != null)
                for (String name : options.definition.values()) groups.computeIfAbsent(name, k -> new Genome());
            Genome[] owners = new Genome[dict.size()];
            int shared = 0;
            String last = null;
            for (var ref : dict.getSequences()) {
                int length = ref.getSequenceLength();
                if (length <= 0) throw new IOException("Invalid length for " + ref.getSequenceName());
                String name = group(ref.getSequenceName(), options);
                if (name == null) continue;
                if (options.separator != null && !name.equals(last) && groups.containsKey(name))
                    throw new IOException("Noncontiguous genome prefix " + name + ". Supply --genome-definition instead.");
                last = name;
                Genome g = groups.computeIfAbsent(name, k -> new Genome());
                owners[ref.getSequenceIndex()] = g;
                g.references++;
                // v0.6.1 counts the entire length of unseen short references. Undo on first hit.
                g.denominator = Math.addExact(g.denominator,
                        length < 2L * options.exclude ? length : length - 2L * options.exclude);
                shared++;
            }
            if (shared == 0) throw new IOException("No shared contigs between genome definition and BAM header");
            if (options.definition != null && shared < options.definition.size())
                warnings.add((options.definition.size() - shared) + " declared contig(s) missing from BAM header. "
                        + "Check identifiers. These contigs contribute no length.");
            if (shared < dict.size()) warnings.add((dict.size() - shared)
                    + " unassigned BAM reference(s) excluded. Check the genome definition.");
            accumulate(reader, dict, owners, options);
            if (groups.values().stream().noneMatch(g -> g.reads > 0))
                warnings.add("No assigned reads passed. Check reference names and pairing flags.");
            return groups;
        }
    }

    private static void accumulate(SamReader reader, SAMSequenceDictionary dict, Genome[] owners,
                                   Options options) throws IOException {
        int active = -1, length = 0;
        var covered = new BitSet();
        var order = new SAMRecordCoordinateComparator();
        SAMRecord previous = null;
        long index = 0;
        for (var read : reader) {
            index++;
            if (previous != null && order.fileOrderCompare(previous, read) > 0)
                throw new IOException("BAM out of coordinate order at record " + index);
            previous = read;
            if (read.getReadUnmappedFlag() || read.isSecondaryOrSupplementary()) continue;
            if (options.properOnly && (!read.getReadPairedFlag() || !read.getProperPairFlag())) continue;
            int tid = read.getReferenceIndex();
            Genome g = owners[tid];
            if (g == null) continue;
            if (tid != active) {
                if (active >= 0) owners[active].covered += covered.cardinality();
                covered.clear();
                active = tid;
                length = dict.getSequence(tid).getSequenceLength();
                g.observed++;
                if (length < 2L * options.exclude) g.denominator -= length;
            }
            var nm = read.getIntegerAttribute("NM");
            if (nm == null || nm < 0) throw new IOException("Missing or invalid NM tag at record " + index);
            if (read.getAlignmentStart() < 1 || read.getAlignmentEnd() > length
                    || read.getAlignmentEnd() < read.getAlignmentStart())
                throw new IOException("Out-of-bounds alignment at record " + index);
            g.reads++;
            // M, = and X contribute depth. D/N only move the cursor. Each mate counts in full.
            for (var block : read.getAlignmentBlocks()) {
                int start = block.getReferenceStart() - 1;
                int end = Math.addExact(start, block.getLength());
                if (start < 0 || end > length || start >= end)
                    throw new IOException("Invalid alignment block at record " + index);
                int from = Math.max(start, options.exclude);
                int to = Math.min(end, length - options.exclude);
                if (from < to) {
                    covered.set(from, to);
                    g.depthSum = Math.addExact(g.depthSum, (long) to - from);
                }
            }
        }
        if (active >= 0) owners[active].covered += covered.cardinality();
    }
}
