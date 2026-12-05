/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Path;

/** MosCoverY's Biostrings subseq and grouped letterFrequency calculation on indexed DNA. */
public final class BiostringsExonGc {
    public static final String RANGES = "chrom\tstart\tend";
    public static final String OUTPUT = RANGES + "\tlength\twidth\tA\tT\tG\tC\tGC\tATGC\tgc_fraction\tgc_rounded";

    private static final MathContext TSV_PRECISION = new MathContext(17, RoundingMode.HALF_EVEN);

    private BiostringsExonGc() {}

    public record Summary(long rows, long noCanonicalBases) {}

    public static Summary summarize(Path fasta, Path fai, BufferedReader ranges, Writer out) throws IOException {
        if (!RANGES.equals(ranges.readLine())) throw new IOException("Expected tab-separated header " + RANGES);
        var index = FastaIndexes.verified(fasta, fai);
        long rows = 0;
        long noCanonicalBases = 0;
        try (var dna = new IndexedFastaSequenceFile(fasta, index)) {
            out.write(OUTPUT + "\n");
            for (String line; (line = ranges.readLine()) != null; ) {
                String[] fields = line.split("\t", -1);
                long lineNumber = rows + 2;
                if (fields.length != 3) throw new IOException("Expected three columns at line " + lineNumber);
                String chrom = fields[0];
                if (!index.hasIndexEntry(chrom)) throw new IOException("Unknown FASTA contig at line " + lineNumber + ": " + chrom);
                int start = coordinate(fields[1], lineNumber);
                int end = coordinate(fields[2], lineNumber);
                long width = (long) end - start + 1;
                if (start < 1 || end > index.getIndexEntry(chrom).getSize() || width < 0)
                    throw new IOException("Invalid one-based closed range at line " + lineNumber + ": " + line);

                var counts = new BaseCounts();
                BsgenomeGetSeq.writeRange(dna, chrom, start, end, false, counts);
                long gc = counts.g + counts.c;
                long atgc = gc + counts.a + counts.t;
                if (atgc == 0) noCanonicalBases++;
                double fraction = (double) gc / atgc;
                out.write(chrom + "\t" + start + "\t" + end + "\t" + (width - 1) + "\t" + width
                    + "\t" + counts.a + "\t" + counts.t + "\t" + counts.g + "\t" + counts.c
                    + "\t" + gc + "\t" + atgc + "\t" + fractionText(fraction) + "\t" + roundHundredth(fraction) + "\n");
                rows++;
            }
        }
        return new Summary(rows, noCanonicalBases);
    }

    // R's text reader can round a shortest round-trip decimal to the neighboring double (e.g. 35/127).
    private static String fractionText(double fraction) {
        if (fraction == 0 || fraction == 1 || Double.isNaN(fraction)) return Double.toString(fraction);
        return new BigDecimal(fraction).round(TSV_PRECISION).stripTrailingZeros().toPlainString();
    }

    private static int coordinate(String text, long line) throws IOException {
        try {
            return Integer.parseInt(text);
        } catch (NumberFormatException failure) {
            throw new IOException("Invalid integer range coordinate at line " + line + ": " + text, failure);
        }
    }

    // R round(x, 2) compares the distances to representable adjacent hundredths before resolving ties.
    static double roundHundredth(double value) {
        if (Double.isNaN(value)) return value;
        double scaled = 100 * value;
        int floor = (int) Math.floor(scaled);
        double lower = floor / 100.0;
        double upper = Math.ceil(scaled) / 100.0;
        double down = value - lower;
        double up = upper - value;
        return up < down || (up == down && (floor & 1) != 0) ? upper : lower;
    }

    private static final class BaseCounts extends Writer {
        private long a, t, g, c;

        @Override public void write(char[] bases, int offset, int size) {
            for (int i = offset; i < offset + size; i++) {
                switch (bases[i]) {
                    case 'A' -> a++;
                    case 'T' -> t++;
                    case 'G' -> g++;
                    case 'C' -> c++;
                    // Other valid DNAString symbols do not belong to either letter group.
                }
            }
        }

        @Override public void flush() {}
        @Override public void close() {}
    }
}
