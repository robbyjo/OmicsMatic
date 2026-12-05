/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.reference.FastaSequenceIndex;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.Writer;
import java.nio.file.Path;

/** BSgenome getSeq for named GRanges on supplied linear, indexed genomic sequences. */
public final class BsgenomeGetSeq {
    public static final String HEADER = "name\tchrom\tstart\tend\tstrand";
    private static final int CHUNK = 65536;
    private static final String LETTERS = "ACGTRYSWKMBDHVN-+.";
    private static final String COMPLEMENTS = "TGCAYRSWMKVHDBN-+.";

    private BsgenomeGetSeq() {}

    /** Validates the exact FASTA/FAI pair and writes ranges in input order. */
    public static long extract(Path fasta, Path fai, BufferedReader ranges, Writer output) throws IOException {
        if (!HEADER.equals(ranges.readLine())) throw new IOException("Expected tab-separated header: " + HEADER);
        FastaSequenceIndex index = FastaIndexes.verified(fasta, fai);
        long count = 0;
        boolean seenStar = false, seenOriented = false;
        try (var reference = new IndexedFastaSequenceFile(fasta, index)) {
            output.write(HEADER + "\tsequence\n");
            for (String line; (line = ranges.readLine()) != null; ) {
                long lineNumber = count + 2;
                String[] cells = line.split("\t", -1);
                if (cells.length != 5) throw new IOException("Expected five tab-separated columns at line " + lineNumber);
                String name = cells[0], chromosome = cells[1], strand = cells[4];
                int start = coordinate(cells[2], lineNumber), end = coordinate(cells[3], lineNumber);
                if (!index.hasIndexEntry(chromosome)) throw new IOException("Unknown reference sequence at line " + lineNumber + ": " + chromosome);
                long length = index.getIndexEntry(chromosome).getSize();
                if (start < 1 || end > length || (long)end + 1 < start)
                    throw new IOException("Range outside linear sequence or negative width at line " + lineNumber
                        + ": " + chromosome + " " + start + "-" + end + " (length " + length + ")");
                switch (strand) {
                    case "*" -> seenStar = true;
                    case "+", "-" -> seenOriented = true;
                    default -> throw new IOException("Expected strand +, - or * at line " + lineNumber);
                }
                if (seenStar && seenOriented) throw new IOException("BSgenome getSeq cannot mix * with + or - strands in one request");
                output.write(name + "\t" + chromosome + "\t" + start + "\t" + end + "\t" + strand + "\t");
                writeRange(reference, chromosome, start, end, strand.equals("-"), output);
                output.write('\n');
                count++;
            }
        }
        return count;
    }

    private static int coordinate(String value, long row) throws IOException {
        try {
            return Integer.parseInt(value);
        } catch (NumberFormatException failure) {
            throw new IOException("Expected an explicit integer coordinate at line " + row + ": " + value, failure);
        }
    }

    private static void writeRange(IndexedFastaSequenceFile reference, String chromosome, long left, long right,
                                   boolean reverse, Writer out) throws IOException {
        while (left <= right) {
            long from = reverse ? Math.max(left, right - CHUNK + 1) : left;
            long to = reverse ? right : Math.min(right, left + CHUNK - 1);
            byte[] bases = reference.getSubsequenceAt(chromosome, from, to).getBases();
            if (bases.length != to - from + 1) throw new IOException("Reference returned a truncated range on " + chromosome);
            char[] text = new char[bases.length];
            for (int i = 0; i < bases.length; i++) {
                int base = Byte.toUnsignedInt(bases[i]);
                if (base >= 'a' && base <= 'z') base -= 'a' - 'A';
                int symbol = LETTERS.indexOf(base);
                if (symbol < 0) throw new IOException("Invalid DNAString symbol on " + chromosome + " at " + (from + i) + " (byte " + base + ")");
                if (reverse) text[bases.length - 1 - i] = COMPLEMENTS.charAt(symbol);
                else text[i] = LETTERS.charAt(symbol);
            }
            out.write(text);
            if (reverse) right = from - 1;
            else left = to + 1;
        }
    }
}
