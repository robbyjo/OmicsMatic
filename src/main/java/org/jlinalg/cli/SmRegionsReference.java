/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.reference.FastaSequenceIndex;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import org.jlinalg.sequence.FastaIndexes;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.regex.Pattern;

/** One-based, closed intervals on a plain FASTA. Never creates a sidecar. */
final class SmRegionsReference implements AutoCloseable {
    private static final int BLOCK = 65536;
    private static final Pattern HUMAN = Pattern.compile("(?:chr)?([1-9]|1[0-9]|2[0-2]|[XYM])");
    private final Path path;
    private final long size;
    private final FastaSequenceIndex index;
    private final IndexedFastaSequenceFile reader;

    SmRegionsReference(Path fasta) throws IOException {
        path = fasta;
        size = Files.size(path);
        Path fai = path.resolveSibling(path.getFileName() + ".fai");
        try {
            index = Files.exists(fai) ? FastaIndexes.verified(path, fai) : FastaIndexes.build(path);
            checkSpacing(path);
            reader = new IndexedFastaSequenceFile(path, index);
        } catch (RuntimeException e) {
            throw new IOException("Cannot index plain reference FASTA " + path, e);
        }
    }

    // FastaIndexes counts spaces and tabs as bytes. An embedded space before a
    // queried interval would therefore shift its coordinates even if the interval
    // itself contained only ACGTN. Keep other IUPAC checks local to the query.
    private static void checkSpacing(Path fasta) throws IOException {
        try (var input = Files.newInputStream(fasta)) {
            byte[] buf = new byte[BLOCK];
            boolean lineStart = true, header = false;
            for (int n; (n = input.read(buf)) != -1;) {
                for (int i = 0; i < n; i++) {
                    byte b = buf[i];
                    if (lineStart) header = b == '>';
                    if (!header && (b == ' ' || b == '\t' || b == '>'))
                        throw new IOException("Unexpected whitespace or embedded header in FASTA sequence");
                    lineStart = b == '\n';
                }
            }
        }
    }

    private String resolve(String name) throws IOException {
        if (name == null || name.isBlank()) throw new IOException("Missing FASTA contig name");
        var match = HUMAN.matcher(name);
        if (match.matches()) {
            String bare = match.group(1), prefixed = "chr" + bare;
            boolean hasBare = index.hasIndexEntry(bare), hasPrefixed = index.hasIndexEntry(prefixed);
            if (hasBare && hasPrefixed)
                throw new IOException("Ambiguous FASTA contigs " + bare + " and " + prefixed);
            if (hasBare) return bare;
            if (hasPrefixed) return prefixed;
        } else if (index.hasIndexEntry(name)) return name;
        throw new IOException("Missing FASTA contig " + name);
    }

    String bases(String chromosome, int start, int end) throws IOException {
        chromosome = resolve(chromosome);
        if (start < 1 || end < start || end > index.getIndexEntry(chromosome).getSize())
            throw new IOException("Invalid reference interval " + chromosome + ":" + start + "-" + end);
        if (Files.size(path) != size) throw new IOException("Reference FASTA changed after indexing");
        var result = new StringBuilder(Math.min(BLOCK, end - start + 1));
        for (long left = start; left <= end; left += BLOCK) {
            long right = Math.min(end, left + BLOCK - 1);
            byte[] sequence;
            try {
                sequence = reader.getSubsequenceAt(chromosome, left, right).getBases();
            } catch (RuntimeException e) {
                throw new IOException("Cannot read reference " + chromosome + ":" + left + "-" + right, e);
            }
            if (sequence.length != right - left + 1)
                throw new IOException("Truncated reference sequence on " + chromosome);
            for (int i = 0; i < sequence.length; i++) {
                char base = Character.toUpperCase((char) (sequence[i] & 255));
                if ("ACGTN".indexOf(base) < 0)
                    throw new IOException("Expected ACGTN at " + chromosome + ":" + (left + i));
                result.append(base);
            }
        }
        return result.toString();
    }

    @Override public void close() throws IOException { reader.close(); }
}
