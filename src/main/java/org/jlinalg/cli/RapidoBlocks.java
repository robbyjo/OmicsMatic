/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.HashMap;
import java.util.Map;
import java.util.NavigableMap;
import java.util.TreeMap;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** RapidoPGS GRanges point overlaps. The last matching source row supplies ld.block. */
final class RapidoBlocks {
    private static final Pattern CHROMOSOME = Pattern.compile("chr(?:[1-9][0-9]*|X|Y|M|MT)");
    private final Map<String,NavigableMap<Integer,String>> changes = new HashMap<>();

    private RapidoBlocks() {}

    static RapidoBlocks read(Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        Pin pin = input(opts, "blocks");
        var blocks = new RapidoBlocks();
        long rows = 0;
        try (var table = open(pin.path(), "CHR", "START", "END")) {
            for (var row : table) {
                rows++;
                String chr = field(row, "CHR");
                if (!CHROMOSOME.matcher(chr).matches())
                    throw new IOException("Expected a literal chromosome label such as chr1 in CHR at block " + rows);
                int start = coordinate(field(row, "START"), "START", rows);
                int end = coordinate(field(row, "END"), "END", rows);
                if (end < start || end == 0)
                    throw new IOException("Require END >= START and a positive END at block " + rows);
                blocks.add(chr, start, end, Long.toString(rows));
            }
        }
        pin.check();
        if (rows == 0) throw new IOException("No intervals in --blocks");
        manifest.put("blocks_sha256", pin.sha256());
        manifest.put("block_rows", rows);
        manifest.put("block_chromosomes", blocks.changes.size());
        manifest.put("block_mapping", "Inclusive endpoints, last overlapping source row, global one-based row IDs");
        return blocks;
    }

    private static int coordinate(String value, String column, long row) throws IOException {
        try {
            int bp = Integer.parseInt(value);
            if (bp >= 0) return bp;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a nonnegative 32-bit integer in " + column + " at block " + row);
    }

    private void add(String chr, int start, int end, String id) {
        var map = changes.computeIfAbsent(chr, key -> new TreeMap<>());
        // Overlay this closed interval in file order. Restore the previous mapping
        // (including an unmapped gap) immediately after it. No per-base expansion.
        if (end < Integer.MAX_VALUE) {
            var right = map.floorEntry(end + 1);
            map.put(end + 1, right == null ? null : right.getValue());
        }
        map.subMap(start, true, end, true).clear();
        map.put(start, id);
    }

    String find(String chr, int bp) {
        var map = changes.get("chr" + chr);
        if (map == null) return null;
        var match = map.floorEntry(bp);
        return match == null ? null : match.getValue();
    }
}
