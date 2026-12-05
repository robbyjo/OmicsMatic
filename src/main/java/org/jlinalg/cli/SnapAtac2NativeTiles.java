/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** A Matrix Market coordinate stream plus explicit barcode and compact interval axes. */
final class SnapAtac2NativeTiles implements AutoCloseable {
    private final Path results, entries;
    private final SnapAtac2NativeGenome genome;
    private final BufferedWriter barcodes, coordinates;
    long kept;
    private long nonzero;

    SnapAtac2NativeTiles(SnapAtac2NativeGenome genome, int bin, Path results, Path scratch) throws IOException {
        this.genome = genome;
        this.results = results;
        if (bin == 0) { entries = null; barcodes = null; coordinates = null; return; }
        entries = scratch.resolve("entries.tsv");
        try (var axis = Files.newBufferedWriter(results.resolve("tile-chromosomes.tsv"))) {
            axis.write("chromosome\tlength_bp\tfirst_column\tn_tiles\tbin_size\n");
            for (var c : genome.chromosomes) if (c.firstTile >= 0)
                axis.write(c.name + "\t" + c.length + "\t" + (c.firstTile + 1) + "\t" + c.nTiles + "\t" + bin + "\n");
        }
        barcodes = Files.newBufferedWriter(results.resolve("tile-barcodes.tsv"));
        barcodes.write("barcode\n");
        coordinates = Files.newBufferedWriter(entries);
    }

    void accept(String barcode, SortedMap<Long,Long> tiles) throws IOException {
        kept++;
        if (entries == null) return;
        barcodes.write(barcode + "\n");
        for (var entry : tiles.entrySet()) if (entry.getValue() > 0) {
            nonzero++;
            coordinates.write(kept + " " + (entry.getKey() + 1) + " " + entry.getValue() + "\n");
        }
    }

    @Override public void close() throws IOException {
        if (entries == null) return;
        try (barcodes; coordinates) { /* Close both streams before copying the entries. */ }
        try (var out = SnapAtac2Native.gzipWriter(results.resolve("tiles.mtx.gz"));
             var data = Files.newBufferedReader(entries, StandardCharsets.UTF_8)) {
            out.write("%%MatrixMarket matrix coordinate integer general\n" + kept + " " + genome.tileCount + " " + nonzero + "\n");
            data.transferTo(out);
        }
    }
}
