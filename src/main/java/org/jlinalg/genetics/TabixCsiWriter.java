/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import htsjdk.samtools.Bin;
import htsjdk.samtools.BinningIndexContent;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.util.LittleEndianOutputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;

/** Serializes HTSJDK interval bins as BGZF-compressed CSI v1 with tabix metadata. */
final class TabixCsiWriter {
    private TabixCsiWriter() { }

    static VcfCsiIndex.Summary write(TabixIndex tabix, Path newIndex) throws IOException {
        var names = new ByteArrayOutputStream();
        for (String name : tabix.getSequenceNames()) {
            if (name.isEmpty() || name.codePoints().anyMatch(Character::isISOControl)) {
                throw new IOException("Invalid CSI contig identifier");
            }
            names.writeBytes(name.getBytes(StandardCharsets.UTF_8));
            names.write(0);
            if (names.size() > 16777216) throw new IOException("CSI contig-name bytes exceed bound");
        }
        int bins = 0;
        long chunks = 0;
        Path temporary = Files.createTempFile(newIndex.toAbsolutePath().getParent(), ".tabix-csi-", ".tmp");
        try {
            try (var out = new LittleEndianOutputStream(new BlockCompressedOutputStream(
                    Files.newOutputStream(temporary, StandardOpenOption.WRITE), (Path)null))) {
                out.write(new byte[]{'C','S','I',1});
                out.writeInt(14);
                out.writeInt(5);
                out.writeInt(Math.addExact(28, names.size()));
                var format = tabix.getFormatSpec();
                out.writeInt(format.flags);
                out.writeInt(format.sequenceColumn);
                out.writeInt(format.startPositionColumn);
                out.writeInt(format.endPositionColumn);
                out.writeInt(format.metaCharacter);
                out.writeInt(format.numHeaderLinesToSkip);
                out.writeInt(names.size());
                out.write(names.toByteArray());
                out.writeInt(tabix.getSequenceNames().size());
                BinningIndexContent[] references = tabix.getIndices();
                if (references.length != tabix.getSequenceNames().size()) {
                    throw new IOException("HTSJDK reference/index inventory differs");
                }
                for (BinningIndexContent reference : references) {
                    var dataBins = new ArrayList<Bin>();
                    if (reference != null) for (Bin bin : reference.getBins()) {
                        if (bin != null && bin.containsChunks()) dataBins.add(bin);
                    }
                    out.writeInt(dataBins.size());
                    for (Bin bin : dataBins) {
                        int id = bin.getBinNumber();
                        if (id < 0 || id >= 37449) throw new IOException("Unexpected CSI data-bin number");
                        int level = 0;
                        for (int k = 1; k <= 5; k++) if (id >= ((1 << (3*k))-1)/7) level = k;
                        int firstBin = ((1 << (3*level))-1)/7;
                        int start = (id-firstBin) << (14+3*(5-level));
                        long offset = reference.getLinearIndex().getMinimumOffset(start+1);
                        out.writeInt(id);
                        out.writeLong(offset);
                        out.writeInt(bin.getChunkList().size());
                        for (var chunk : bin.getChunkList()) {
                            out.writeLong(chunk.getChunkStart());
                            out.writeLong(chunk.getChunkEnd());
                            chunks++;
                        }
                        bins++;
                    }
                }
                out.writeLong(0); // Optional n_no_coor; these coordinate-sorted tracks have no unplaced records.
            }
            Files.move(temporary, newIndex);
            return new VcfCsiIndex.Summary(tabix.getSequenceNames().size(), bins, chunks);
        } finally {
            Files.deleteIfExists(temporary);
        }
    }
}
