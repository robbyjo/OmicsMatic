/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.FastqIO;
import org.jlinalg.sequence.SamFlagStatistics;

final class StrobealignData {
    private StrobealignData() { }

    private static boolean isGzip(Path file) throws IOException {
        try (var stream = Files.newInputStream(file)) {
            return stream.read() == 0x1f && stream.read() == 0x8b;
        }
    }

    private static BufferedReader fastaReader(Path file) throws IOException {
        if (!isGzip(file)) return Files.newBufferedReader(file);
        var raw = Files.newInputStream(file);
        try {
            return new BufferedReader(new InputStreamReader(new java.util.zip.GZIPInputStream(raw),
                    java.nio.charset.StandardCharsets.UTF_8));
        } catch (IOException | RuntimeException ex) { raw.close(); throw ex; }
    }

    static Map<String,Integer> dictionary(Path fasta) throws IOException {
        Map<String,Integer> contigs = new LinkedHashMap<>();
        try (var in = fastaReader(fasta)) {
            String name = null, line;
            long length = 0;
            while ((line = in.readLine()) != null) {
                if (line.startsWith(">")) {
                    if (name != null) add(contigs,name,length);
                    name = line.substring(1).strip().split("\\s+",2)[0];
                    length = 0;
                } else if (!line.isEmpty()) {
                    if (name == null) throw new IOException("FASTA sequence precedes its header");
                    length += line.length();
                }
            }
            if (name != null) add(contigs,name,length);
        }
        if (contigs.isEmpty()) throw new IOException("Empty reference FASTA");
        return contigs;
    }

    private static void add(Map<String,Integer> contigs, String name, long length) throws IOException {
        if (name.isEmpty() || length == 0 || length > Integer.MAX_VALUE)
            throw new IOException("Invalid SAM reference name or length for " + name);
        if (contigs.putIfAbsent(name,(int)length) != null) throw new IOException("Repeated FASTA name " + name);
    }

    static long checkReads(Path first, Path second, boolean interleaved, Path combined) throws IOException {
        if (second != null && Files.isSameFile(first,second)) throw new IOException("Mate files must be distinct");
        long ends = 0;
        try (var r1 = new FastqIO.Reader(first, isGzip(first));
             var r2 = second == null ? null : new FastqIO.Reader(second, isGzip(second));
             var out = combined == null ? null : new FastqIO.Writer(combined)) {
            FastqIO.Read a;
            while ((a = r1.next()) != null) {
                ends++;
                if (r2 != null || interleaved) {
                    var b = (r2 == null ? r1 : r2).next();
                    if (b == null || !a.pairId().equals(b.pairId()))
                        throw new IOException("Mate count, name or ordering differs at " + a.header());
                    if (out != null) { out.write(a); out.write(b); }
                    ends++;
                }
            }
            if (r2 != null && r2.next() != null) throw new IOException("Second FASTQ contains extra mates");
        }
        if (ends == 0) throw new IOException("No reads in FASTQ");
        return ends;
    }

    static long audit(Path sam, Map<String,Integer> expected, long readEnds, String profile,
                      Path result, Map<String,Object> manifest) throws IOException {
        var stats = new SamFlagStatistics();
        long primary = 0, mapped = 0;
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).open(sam)) {
            var seqs = reader.getFileHeader().getSequenceDictionary().getSequences();
            if (seqs.size() != expected.size()) throw new IOException("SAM and input FASTA dictionary sizes differ");
            for (var seq : seqs) {
                if (!Objects.equals(expected.get(seq.getSequenceName()),seq.getSequenceLength()))
                    throw new IOException("SAM and FASTA reference differ for " + seq.getSequenceName());
            }
            for (var record : reader) {
                stats.add(record);
                if (!record.isSecondaryOrSupplementary()) {
                    primary++;
                    if (!record.getReadUnmappedFlag()) mapped++;
                }
                if (profile.equals("locityper-target") && record.getReadPairedFlag())
                    throw new IOException("Target mapping unexpectedly assigned SAM pairing flags");
            }
        }
        if (primary > readEnds || (!profile.equals("locityper-background") && primary != readEnds))
            throw new IOException("Input read ends " + readEnds + " disagree with primary SAM records " + primary);
        Files.writeString(result.resolve("flagstat.json"), NextflowJson.json(stats.groups()) + "\n");
        manifest.put("primary_records",primary);
        manifest.put("primary_mapped",mapped);
        return mapped;
    }
}
