/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import htsjdk.samtools.BinningIndexContent;
import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.BlockCompressedStreamConstants;
import htsjdk.tribble.Feature;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.index.tabix.TabixIndexCreator;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;

/** Creates a CSI index for BGZF BED files with zero-based, half-open coordinates. */
public final class BedCsiIndex {
    private BedCsiIndex() { }

    private record Interval(String getContig, int getStart, int getEnd) implements Feature { }

    /**
     * Accepts sorted BED tracks through coordinate 2^29, including header-only tracks.
     * Existing files are preserved if validation or index creation fails.
     */
    public static void create(Path bed, Path index) throws IOException {
        if (!Files.isRegularFile(bed) || Files.exists(index, LinkOption.NOFOLLOW_LINKS)) {
            throw new IOException("Require an existing BGZF BED and an unused CSI destination");
        }
        if (BlockCompressedInputStream.checkTermination(bed)
                != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK) {
            throw new IOException("The BED file needs a complete BGZF EOF block");
        }
        long size = Files.size(bed);
        if (size >= (1L << 48)) throw new IOException("BED file exceeds the BGZF virtual offset range");
        long endOfData = (size - BlockCompressedStreamConstants.EMPTY_GZIP_BLOCK.length) << 16;
        var creator = new TabixIndexCreator(TabixFormat.BED);
        var contigs = new HashSet<String>();
        String current = null;
        int previous = -1;
        TabixIndex tabix;
        try (var input = new BlockCompressedInputStream(bed.toFile())) {
            input.setCheckCrcs(true);
            while (true) {
                long offset = input.getFilePointer();
                String line = input.readLine();
                if (line == null) break;
                if (line.startsWith("#")) continue;
                int firstTab = line.indexOf('\t');
                int secondTab = line.indexOf('\t', firstTab + 1);
                int thirdTab = line.indexOf('\t', secondTab + 1);
                if (firstTab < 1 || secondTab <= firstTab + 1) throw new IOException("Expected BED coordinates");
                String contig = line.substring(0, firstTab);
                int start = Integer.parseInt(line, firstTab + 1, secondTab, 10);
                int end = Integer.parseInt(line, secondTab + 1, thirdTab < 0 ? line.length() : thirdTab, 10);
                if (start < 0 || end < start || end > (1 << 29)) {
                    throw new IOException("BED coordinates outside the supported range 0..2^29");
                }
                if (!contig.equals(current)) {
                    if (!contigs.add(contig)) throw new IOException("BED contig occurs in disjoint blocks: " + contig);
                    current = contig;
                    previous = -1;
                }
                if (start < previous) throw new IOException("BED starts are unsorted on " + contig);
                previous = start;
                // Bin an empty interval at its boundary. htslib applies the final
                // overlap test against the original BED row when it reads the chunk.
                int firstBase = Math.min(start + 1, 1 << 29);
                creator.addFeature(new Interval(current, firstBase, Math.max(firstBase, end)), offset);
            }
            tabix = contigs.isEmpty()
                    ? new TabixIndex(TabixFormat.BED, List.of(), new BinningIndexContent[0])
                    : (TabixIndex)creator.finalizeIndex(endOfData);
        } catch (RuntimeException failure) {
            throw new IOException("Cannot index the BGZF BED coordinates", failure);
        }
        TabixCsiWriter.write(tabix, index);
    }
}
