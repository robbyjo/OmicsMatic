/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.reference.FastaSequenceIndex;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import org.jlinalg.sequence.FastaIndexes;
import java.io.IOException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;

/** Validates the plus-strand reference coordinates used by PHG's pairwise MAF reader. */
final class TasselReference implements AutoCloseable {
    private final FastaSequenceIndex index;
    private final IndexedFastaSequenceFile fasta;
    private final Map<String,String> names = new HashMap<>();

    TasselReference(Path reference) throws IOException {
        index = FastaIndexes.build(reference);
        for (var entry : index) {
            String contig = entry.getContig();
            String normalized = contig.toUpperCase(Locale.ROOT).replace("CHROMOSOME", "").replace("CHR", "");
            if (normalized.isEmpty() || names.putIfAbsent(normalized, contig) != null)
                throw new IOException("Ambiguous TASSEL chromosome name in FASTA: " + contig);
        }
        if (names.isEmpty()) throw new IOException("Supply a named, nonempty reference FASTA");
        fasta = new IndexedFastaSequenceFile(reference, index);
    }

    record Counts(long blocks, long reverseQueryBlocks) {}

    Counts verify(Path maf) throws IOException {
        long[] counts = new long[2];
        TasselMaf.read(maf, block -> {
            String[] header = block.header().split("\\s+", 3);
            if (header.length < 2 || !header[1].startsWith("score="))
                throw new IOException("PHG needs a numeric score immediately following a on line " + block.line());
            double score;
            try { score = Double.parseDouble(header[1].substring(6)); }
            catch (NumberFormatException ex) { throw new IOException("Invalid MAF block score on line " + block.line()); }
            if (!Double.isFinite(score)) throw new IOException("Nonfinite MAF score on line " + block.line());
            TasselMaf.Row row = block.reference();
            if (!row.strand().equals("+")) throw new IOException("PHG 1.9 requires a forward reference row. Check MAF block " + block.number());
            if (row.sourceSize() > Integer.MAX_VALUE || block.query().sourceSize() > Integer.MAX_VALUE)
                throw new IOException("PHG 1.9 uses signed 32-bit chromosome coordinates. Check MAF block " + block.number());
            String key = row.source().substring(row.source().lastIndexOf('.') + 1).toUpperCase(Locale.ROOT);
            if (key.startsWith("CHROMOSOME")) key = key.substring(10);
            if (key.startsWith("CHR")) key = key.substring(3);
            String contig = names.get(key);
            if (contig == null || index.getIndexEntry(contig).getSize() != row.sourceSize())
                throw new IOException("MAF reference name or length disagrees with the FASTA for " + row.source()
                        + ". PHG uses the last dot-delimited reference name component");
            if (row.size() == 0 || block.query().size() == 0)
                throw new IOException("PHG requires nonempty aligned sequences. Check MAF block " + block.number());
            long consumed = 0;
            int column = 0;
            while (consumed < row.size()) {
                int width = (int) Math.min(65536, row.size() - consumed);
                long start = row.start() + consumed + 1;
                byte[] part = fasta.getSubsequenceAt(contig, start, start + width - 1).getBases();
                for (byte value : part) {
                    while (row.sequence().charAt(column) == '-') column++;
                    if (row.sequence().charAt(column++) != Character.toUpperCase((char) value))
                        throw new IOException("MAF reference bases disagree with the supplied FASTA at "
                                + contig + ":" + (row.start() + consumed + 1));
                    consumed++;
                }
            }
            counts[0]++;
            if (block.query().strand().equals("-")) counts[1]++;
        });
        return new Counts(counts[0], counts[1]);
    }

    @Override public void close() throws IOException { fasta.close(); }
}
