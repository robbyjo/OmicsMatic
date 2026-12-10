/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class RannGraphNeighbors {
    private static final String HEADER = "query_id\trank\tindex\tneighbor_id\tdistance";
    private static final double MISSING_DISTANCE = Math.sqrt(Double.MAX_VALUE);
    private RannGraphNeighbors() {}

    static class Counts {
        int k;
        long missing, far, self, reciprocal;

        void checkBlock(int size) throws IOException {
            if (k == 0) k = size;
            if (size != k) throw new IOException("Inconsistent number of ranks per query");
        }
    }

    static Counts write(RannInputs.Matrix coords, Map<String,Integer> indices, Path neighbors,
                        double cutoff, boolean dropSelf, boolean collapse, Path edgeFile) throws IOException {
        var counts = new Counts();
        boolean[] visited = new boolean[indices.size()];
        Set<Long> pairs = collapse ? new HashSet<>() : null;
        Set<Integer> hits = new HashSet<>();
        int blocks = 0, query = -1, rank = 0;
        double lastDistance = 0;
        boolean missingSeen = false;
        try (var reader = Files.newBufferedReader(neighbors); var writer = Files.newBufferedWriter(edgeFile)) {
            if (!HEADER.equals(reader.readLine())) throw new IOException("Expected the five-column rann neighbors.tsv header");
            writer.write("from\tto\tweight\n");
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 5) throw new IOException("Expected five fields per neighbor");
                Integer from = indices.get(fields[0]);
                if (from == null) throw new IOException("Unknown query ID " + fields[0] + ". Use a self-query of --data");
                if (from != query) {
                    if (visited[from]) throw new IOException("Repeated query block for " + fields[0]);
                    if (query >= 0) counts.checkBlock(rank);
                    visited[from] = true;
                    blocks++;
                    query = from;
                    rank = 0;
                    lastDistance = 0;
                    missingSeen = false;
                    hits.clear();
                }
                if (Integer.parseInt(fields[1]) != ++rank || rank > indices.size())
                    throw new IOException("Invalid rank at query " + fields[0]);
                int index = Integer.parseInt(fields[2]);
                double distance = Double.parseDouble(fields[4]);
                if (index == 0) {
                    if (!fields[3].equals("NA") || !Double.isFinite(distance)
                            || Math.abs(distance - MISSING_DISTANCE) > 8 * Math.ulp(MISSING_DISTANCE))
                        throw new IOException("Invalid radius sentinel for " + fields[0]);
                    counts.missing++;
                    missingSeen = true;
                    continue;
                }
                if (missingSeen || !Double.isFinite(distance) || distance < lastDistance)
                    throw new IOException("Invalid neighbor distance or rank ordering for " + fields[0]);
                lastDistance = distance;
                int to = index - 1;
                if (index < 1 || index > coords.ids().size() || !fields[3].equals(coords.ids().get(to)) || !hits.add(to))
                    throw new IOException("Invalid, repeated or mismatched neighbor index for " + fields[0]);
                double sum = 0;
                for (int j = 0; j < coords.axes().size(); j++) {
                    double difference = coords.points()[from][j] - coords.points()[to][j];
                    sum += difference * difference;
                }
                double expected = Math.sqrt(sum);
                if (!Double.isFinite(expected) || Math.abs(expected - distance) > 16 * Math.ulp(expected))
                    throw new IOException("Distance disagrees with coordinates for " + fields[0] + " and " + fields[3]);
                if (distance > cutoff) { counts.far++; continue; }
                if (dropSelf && from == to) { counts.self++; continue; }
                if (collapse) {
                    long key = ((long) Math.min(from, to) << 32) | Math.max(from, to);
                    if (!pairs.add(key)) { counts.reciprocal++; continue; }
                }
                writer.write(RannGraphCli.igraphName(fields[0]) + "\t" + RannGraphCli.igraphName(fields[3]) + "\t" + fields[4] + "\n");
            }
        }
        if (blocks != indices.size()) throw new IOException("Missing query blocks. Run nn2 with the entire data table as query");
        counts.checkBlock(rank);
        return counts;
    }
}
