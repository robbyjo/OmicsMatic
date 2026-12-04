/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.DataInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** NextSeq 500/550 lane index. Calls, filter flags and positions use the same physical cluster order. */
final class BclLaneInput {
    private final Map<Integer,Integer> counts = new LinkedHashMap<>();
    private long clusterCount;

    static BclLaneInput discover(int lane, Path directory, Map<Path,String> hashes) throws IOException {
        Path index = directory.resolve("s_" + lane + ".bci");
        if (!Files.exists(index) && !Files.exists(directory.resolve("0001.bcl.bgzf"))) return null;
        if (Files.isDirectory(directory.resolve("C1.1"))) {
            throw new IOException("Mixed aggregated and per-tile base calls in " + directory);
        }
        long bytes = Files.size(index);
        if (bytes == 0 || bytes % 8 != 0) throw new IOException("Invalid lane BCI record length: " + index);
        hashes.put(index, FollowupSupport.hash(index));
        var result = new BclLaneInput();
        try (var input = new DataInputStream(new java.io.BufferedInputStream(Files.newInputStream(index)))) {
            for (long pos = 0; pos < bytes; pos += 8) {
                int tile = BclTile.le(input);
                int count = BclTile.le(input);
                if (tile <= 0 || count < 0 || result.counts.putIfAbsent(tile, count) != null) {
                    throw new IOException("Invalid or duplicate BCI tile in " + index);
                }
                result.clusterCount += count;
                if (result.clusterCount > 0xffff_ffffL) throw new IOException("Lane BCI exceeds the BCL count range");
            }
            if (input.read() != -1) throw new IOException("Lane BCI changed during read: " + index);
        }
        return result;
    }

    Set<Integer> tiles() { return counts.keySet(); }

    @FunctionalInterface
    interface Visitor {
        void visit(BclRun.Tile tile, BclTile input) throws IOException;
    }

    static void readSelected(BclRun run, List<BclRun.Tile> tiles, Map<Integer,BclLaneInput> aggregated,
                             boolean assumePass, Map<Path,String> hashes, BclCbcl cbcl, Visitor visitor) throws IOException {
        Map<Integer,List<BclRun.Tile>> lanes = new LinkedHashMap<>();
        for (var tile : tiles) lanes.computeIfAbsent(tile.lane(), ignored -> new ArrayList<>()).add(tile);
        for (var lane : lanes.entrySet()) {
            BclLaneInput layout = aggregated.get(lane.getKey());
            if (layout != null) {
                layout.read(run, lane.getKey(), lane.getValue(), assumePass, hashes, visitor);
            } else {
                for (var tile : lane.getValue()) {
                    try (BclTile input = BclTile.open(run, tile, assumePass, hashes, cbcl)) {
                        visitor.visit(tile, input);
                        input.verifyEnd();
                    }
                }
            }
        }
    }

    private void read(BclRun run, int lane, List<BclRun.Tile> tiles, boolean assumePass,
                      Map<Path,String> hashes, Visitor visitor) throws IOException {
        Path directory = run.lane(tiles.get(0));
        String stem = "s_" + lane;
        Set<Integer> requested = new HashSet<>();
        for (var tile : tiles) requested.add(tile.number());
        try (var input = new BclTile(run.cycles())) {
            for (int cycle = 1; cycle <= run.cycles(); cycle++) {
                Path path = directory.resolve(String.format(Locale.ROOT, "%04d.bcl.bgzf", cycle));
                DataInputStream calls = input.openFile(path, hashes);
                checkCount(calls, path);
                input.cycles.add(calls);
            }
            Path filter = BclTile.select(directory.resolve(stem + ".filter"), false);
            if (filter != null) {
                input.filter = input.openFile(filter, hashes);
                if (BclTile.le(input.filter) != 0 || BclTile.le(input.filter) != 3) {
                    throw new IOException("Invalid aggregated lane filter header: " + filter);
                }
                checkCount(input.filter, filter);
            } else if (!assumePass) {
                throw new IOException("Missing lane filter for " + stem + ". Restore it or explicitly set --assume-pass true for filter-free inputs");
            }
            Path intensities = run.root().resolve("Data/Intensities").resolve(BclRun.laneName(lane));
            Path locs = BclTile.select(intensities.resolve(stem + ".locs"), true);
            input.positions = input.openFile(locs, hashes);
            if (BclTile.le(input.positions) != 1 || Float.intBitsToFloat(BclTile.le(input.positions)) != 1f) {
                throw new IOException("Invalid aggregated lane LOCS header: " + locs);
            }
            checkCount(input.positions, locs);
            for (var entry : counts.entrySet()) {
                input.clusters = entry.getValue();
                if (requested.contains(entry.getKey())) {
                    visitor.visit(new BclRun.Tile(lane, entry.getKey()), input);
                } else {
                    for (var cycle : input.cycles) cycle.skipNBytes(input.clusters);
                    input.positions.skipNBytes(8L * input.clusters);
                    if (input.filter != null) input.filter.skipNBytes(input.clusters);
                }
            }
            input.verifyEnd();
        }
    }

    private void checkCount(DataInputStream stream, Path path) throws IOException {
        if (Integer.toUnsignedLong(BclTile.le(stream)) != clusterCount) {
            throw new IOException("Lane cluster count differs from the BCI: " + path);
        }
    }
}
