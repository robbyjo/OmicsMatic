/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Pairwise genotype comparisons in PLINK marker order. Bit counts avoid a per-pair genotype matrix. */
final class Readv2Panel {
    record Counts(long overlapping, long twiceMismatches) {
        double p0() { return twiceMismatches / (2.0 * overlapping); }
    }
    record Windows(int[] ends, int markers) {
        // Adjacent upstream windows both include the marker immediately preceding a bin change.
        int first(int i) { return i == 0 ? 0 : ends[i - 1] - 1; }
    }
    static final class Sample {
        final String id;
        final long[] called, heterozygous, homozygousAlt;
        boolean hasHeterozygote;
        Sample(String id, int words) {
            this.id = id;
            called = new long[words];
            heterozygous = new long[words];
            homozygousAlt = new long[words];
        }
        void add(int locus, int plinkCode) {
            if (plinkCode == 1) return;
            int word = locus >>> 6;
            long mask = 1L << (locus & 63);
            called[word] |= mask;
            if (plinkCode == 3) homozygousAlt[word] |= mask;
            if (plinkCode == 2) {
                heterozygous[word] |= mask;
                hasHeterozygote = true;
            }
        }
        Counts compare(Sample other, int start, int end) {
            long calledCount = 0, twiceMismatches = 0;
            int from = start >>> 6, to = (end - 1) >>> 6;
            for (int w = from; w <= to; ++w) {
                long mask = called[w] & other.called[w];
                if (w == from) mask &= -1L << (start & 63);
                if (w == to) mask &= -1L >>> (63 - ((end - 1) & 63));
                long het = (heterozygous[w] | other.heterozygous[w]) & mask;
                long opposite = (homozygousAlt[w] ^ other.homozygousAlt[w]) & (mask & ~het);
                calledCount += Long.bitCount(mask);
                twiceMismatches += Long.bitCount(het) + 2L * Long.bitCount(opposite);
            }
            return new Counts(calledCount, twiceMismatches);
        }
    }
    final List<Sample> samples;
    final int[] positions;
    final int famRows;
    private Readv2Panel(List<Sample> samples, int[] positions, int famRows) {
        this.samples = samples;
        this.positions = positions;
        this.famRows = famRows;
    }
    Windows windows(int size) {
        int[] ends = new int[Math.min(128, positions.length)];
        int n = 0;
        for (int i = 1; i < positions.length; i++) {
            if (Math.floorDiv(positions[i], size) == Math.floorDiv(positions[i - 1], size)) continue;
            if (n == ends.length) ends = Arrays.copyOf(ends, Math.multiplyExact(n, 2));
            ends[n++] = i;
        }
        ends = Arrays.copyOf(ends, n + 1);
        ends[n] = positions.length;
        return new Windows(ends, positions.length);
    }
    private static int[] positions(Path bim) throws IOException {
        int[] data = new int[65536];
        int count = 0;
        try (var in = Files.newBufferedReader(bim)) {
            String line;
            while ((line = in.readLine()) != null) {
                StringTokenizer tokens = new StringTokenizer(line);
                if (tokens.countTokens() != 6) throw new IOException("Expected six BIM fields on row " + (count + 1));
                tokens.nextToken(); tokens.nextToken(); tokens.nextToken();
                if (count == data.length) data = Arrays.copyOf(data, Math.multiplyExact(count, 2));
                try { data[count] = Integer.parseInt(tokens.nextToken()); }
                catch (NumberFormatException e) { throw new IOException("Invalid physical position on BIM row " + (count + 1), e); }
                count++;
            }
        }
        if (count == 0) throw new IOException("BIM contains no markers. Supply a nonempty PLINK data set");
        return Arrays.copyOf(data, count);
    }
    static Readv2Panel open(Path bed, Path bim, Path fam, List<String> warnings) throws IOException {
        List<String> ids = new ArrayList<>();
        Map<String,Integer> last = new LinkedHashMap<>();
        try (var reader = Files.newBufferedReader(fam)) {
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.strip().split("\\s+");
                if (fields.length != 6) throw new IOException("Expected six FAM fields on row " + (ids.size() + 1));
                last.put(fields[1], ids.size());
                ids.add(fields[1]);
            }
        }
        if (last.size() < 2) throw new IOException("Supply at least two distinct individual IDs in the FAM file");
        if (last.size() != ids.size())
            warnings.add("Repeated individual IDs in FAM. READv2 uses the last genotype row for each repeated IID across families. Supply unique IIDs to keep all samples.");
        int[] positions = positions(bim);
        int bytes = Math.toIntExact((ids.size() + 3L) / 4);
        if (Files.size(bed) != 3L + bytes * (long)positions.length)
            throw new IOException("BED size does not match BIM marker count and FAM sample count");
        var samples = new ArrayList<Sample>(last.size());
        int[] sourceRows = new int[last.size()];
        for (var id : last.entrySet()) {
            sourceRows[samples.size()] = id.getValue();
            samples.add(new Sample(id.getKey(), Math.toIntExact((positions.length + 63L) / 64)));
        }
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(bed)))) {
            if (in.readUnsignedByte() != 0x6c || in.readUnsignedByte() != 0x1b || in.readUnsignedByte() != 1)
                throw new IOException("Expected SNP-major PLINK BED. Convert the input to a SNP-major BED/BIM/FAM set");
            byte[] row = new byte[bytes];
            for (int i = 0; i < positions.length; i++) {
                in.readFully(row);
                for (int j = 0; j < sourceRows.length; j++) {
                    int original = sourceRows[j];
                    samples.get(j).add(i, (row[original / 4] >>> (2 * (original % 4))) & 3);
                }
            }
        }
        return new Readv2Panel(samples, positions, ids.size());
    }
}
