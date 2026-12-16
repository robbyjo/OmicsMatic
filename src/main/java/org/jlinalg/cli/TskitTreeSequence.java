/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/** Binary tskit site statistics, including isolated samples in their ancestral state. */
public final class TskitTreeSequence implements AutoCloseable {
    @FunctionalInterface
    public interface SiteConsumer {
        /** A new count matrix for this site, indexed by allele (ancestral first) and sample set. */
        void accept(double position, int[][] alleleCounts) throws IOException;
    }

    private final double length;
    private final int[] flags, samples, edgeParent, edgeChild, insertionOrder, removalOrder;
    private final double[] left, right, position, times;
    private final int[] mutSite, mutNode, mutParent, ancestralOffsets, derivedOffsets;
    private final byte[] ancestral, derived;

    public static TskitTreeSequence open(Path input) throws IOException {
        try (TskitKastore store = new TskitKastore(input)) {
            return new TskitTreeSequence(store);
        }
    }

    private TskitTreeSequence(TskitKastore store) throws IOException {
        require("tskit.trees".equals(new String(store.bytes("format/name"), StandardCharsets.US_ASCII)),
                "Expected a tskit.trees kastore file");
        int[] version = store.ints("format/version", 5);
        require(version.length == 2 && version[0] == 12, "Unsupported tskit format version; expected major version 12");
        double[] span = store.doubles("sequence_length");
        require(span.length == 1 && Double.isFinite(span[0]) && span[0] > 0, "Invalid sequence length");
        length = span[0];
        flags = store.ints("nodes/flags", 5);
        times = store.doubles("nodes/time");
        require(times.length == flags.length, "Inconsistent node table column lengths");
        int count = 0;
        for (int i = 0; i < flags.length; i++) {
            require(Double.isFinite(times[i]), "Nonfinite node time");
            if ((flags[i] & 1) != 0) count++;
        }
        samples = new int[count];
        int s = 0;
        for (int i = 0; i < flags.length; i++) if ((flags[i] & 1) != 0) samples[s++] = i;

        left = store.doubles("edges/left");
        right = store.doubles("edges/right");
        edgeParent = store.ints("edges/parent", 4);
        edgeChild = store.ints("edges/child", 4);
        require(left.length == right.length && left.length == edgeParent.length && left.length == edgeChild.length,
                "Inconsistent edge table column lengths");
        for (int i = 0; i < left.length; i++) {
            require(left[i] >= 0 && left[i] < right[i] && right[i] <= length, "Invalid edge interval");
            require(validNode(edgeParent[i]) && validNode(edgeChild[i]) && times[edgeParent[i]] > times[edgeChild[i]],
                    "Invalid edge node or parent time");
        }
        boolean indexed = store.has("indexes/edge_insertion_order");
        require(indexed == store.has("indexes/edge_removal_order"), "Incomplete edge indexes");
        insertionOrder = order(store, "indexes/edge_insertion_order", left, indexed);
        removalOrder = order(store, "indexes/edge_removal_order", right, indexed);

        position = store.doubles("sites/position");
        for (int i = 0; i < position.length; i++) {
            require(position[i] >= 0 && position[i] < length && (i == 0 || position[i] > position[i - 1]),
                    "Invalid or non-increasing site position");
        }
        mutSite = store.ints("mutations/site", 4);
        mutNode = store.ints("mutations/node", 4);
        mutParent = store.ints("mutations/parent", 4);
        require(mutNode.length == mutSite.length && mutParent.length == mutSite.length,
                "Inconsistent mutation table column lengths");
        for (int i = 0; i < mutSite.length; i++) {
            require(mutSite[i] >= 0 && mutSite[i] < position.length && (i == 0 || mutSite[i - 1] <= mutSite[i]),
                    "Invalid or unsorted mutation site");
            require(validNode(mutNode[i]), "Invalid mutation node");
            int p = mutParent[i];
            require(p == -1 || (p >= 0 && p < i && mutSite[p] == mutSite[i]), "Invalid mutation parent");
        }
        ancestral = store.bytes("sites/ancestral_state");
        ancestralOffsets = store.offsets("sites/ancestral_state_offset", position.length, ancestral.length);
        derived = store.bytes("mutations/derived_state");
        derivedOffsets = store.offsets("mutations/derived_state_offset", mutSite.length, derived.length);
    }

    private boolean validNode(int node) { return node >= 0 && node < flags.length; }

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private static int[] order(TskitKastore store, String key, double[] coordinate, boolean indexed)
            throws IOException {
        if (!indexed) {
            int[] result = new int[coordinate.length];
            for (int i = 0; i < result.length; i++) result[i] = i;
            sort(result, new int[result.length], coordinate, 0, result.length);
            return result;
        }
        int[] result = store.ints(key, 4);
        require(result.length == coordinate.length, "Wrong edge index length for " + key);
        BitSet seen = new BitSet(result.length);
        double last = -1;
        for (int e : result) {
            if (e < 0 || e >= result.length || seen.get(e) || coordinate[e] < last) {
                throw new IOException("Invalid edge permutation or coordinate order for " + key);
            }
            seen.set(e);
            last = coordinate[e];
        }
        return result;
    }

    // Ancestor propagation supports any order of removals (or insertions) sharing a coordinate.
    private static void sort(int[] order, int[] tmp, double[] coordinates, int start, int end) {
        if (end - start < 2) return;
        int mid = start + (end - start) / 2;
        sort(order, tmp, coordinates, start, mid);
        sort(order, tmp, coordinates, mid, end);
        if (coordinates[order[mid - 1]] <= coordinates[order[mid]]) return;
        int i = start, j = mid;
        for (int dst = start; dst < end; dst++) {
            if (j == end || (i < mid && coordinates[order[i]] <= coordinates[order[j]])) tmp[dst] = order[i++];
            else tmp[dst] = order[j++];
        }
        System.arraycopy(tmp, start, order, start, end - start);
    }

    /** Read-only view for native genealogy algorithms. Its arrays belong to this loaded sequence. */
    record MarginalTables(double length, double[] times, int[] samples, double[] left, double[] right,
                          int[] parent, int[] child, int[] insert, int[] remove, double[] sites, int[] mutationNodes) {}

    MarginalTables marginalTables() {
        return new MarginalTables(length, times, samples, left, right, edgeParent, edgeChild,
                insertionOrder, removalOrder, position, mutNode);
    }

    public double sequenceLength() { return length; }

    public int[] sampleNodes() { return samples.clone(); }

    /** Different sets may overlap, but each sample occurs at most once within a set. */
    public void forEachSite(int[][] groups, SiteConsumer visitor) throws IOException {
        Objects.requireNonNull(visitor, "site visitor");
        require(groups != null && groups.length > 0, "Provide at least one sample set");
        int[] sizes = new int[groups.length];
        int[][] descendants = new int[groups.length][flags.length];
        for (int g = 0; g < groups.length; g++) {
            require(groups[g] != null && groups[g].length > 0, "Sample sets must be nonempty");
            sizes[g] = groups[g].length;
            for (int node : groups[g]) {
                require(validNode(node) && (flags[node] & 1) != 0, "Sample set contains a non-sample node");
                require(descendants[g][node] == 0, "Repeated sample in one sample set");
                descendants[g][node] = 1;
            }
        }
        int[] parent = new int[flags.length];
        Arrays.fill(parent, -1);
        int site = 0, insertion = 0, removal = 0, mutation = 0;
        // Sort the three streams together. A site exactly on a breakpoint uses the new tree.
        while (site < position.length || insertion < left.length || removal < right.length) {
            double nextLeft = insertion == left.length ? Double.POSITIVE_INFINITY : left[insertionOrder[insertion]];
            double nextRight = removal == right.length ? Double.POSITIVE_INFINITY : right[removalOrder[removal]];
            double boundary = Math.min(nextLeft, nextRight);
            if (site < position.length && position[site] < boundary) {
                int first = mutation;
                while (mutation < mutSite.length && mutSite[mutation] == site) mutation++;
                visitor.accept(position[site], counts(site, first, mutation, sizes, descendants));
                site++;
            } else {
                while (removal < right.length && right[removalOrder[removal]] == boundary) {
                    changeEdge(removalOrder[removal++], false, parent, descendants);
                }
                while (insertion < left.length && left[insertionOrder[insertion]] == boundary) {
                    changeEdge(insertionOrder[insertion++], true, parent, descendants);
                }
            }
        }
    }

    private void changeEdge(int e, boolean inserting, int[] parent, int[][] descendants) throws IOException {
        int child = edgeChild[e], ancestor = edgeParent[e];
        require(parent[child] == (inserting ? -1 : ancestor), "Contradictory child-parent edges in a marginal tree");
        parent[child] = inserting ? ancestor : -1;
        int sign = inserting ? 1 : -1;
        for (int p = ancestor; p != -1; p = parent[p]) {
            for (int[] set : descendants) set[p] += sign * set[child];
        }
    }

    private int[][] counts(int site, int first, int end, int[] sizes, int[][] descendants) throws IOException {
        if (first == end) return new int[][] {sizes.clone()};
        if (end - first == 1) {
            if (Arrays.equals(ancestral, ancestralOffsets[site], ancestralOffsets[site + 1],
                    derived, derivedOffsets[first], derivedOffsets[first + 1])) return new int[][] {sizes.clone()};
            int[][] counts = new int[2][sizes.length];
            for (int g = 0; g < sizes.length; g++) {
                counts[1][g] = descendants[g][mutNode[first]];
                counts[0][g] = sizes[g] - counts[1][g];
            }
            return counts;
        }
        // Raw state bytes are compared losslessly, including multibase, empty or non-ASCII states.
        Map<String, Integer> alleles = new HashMap<>();
        List<int[]> result = new ArrayList<>();
        alleles.put(state(ancestral, ancestralOffsets, site), 0);
        result.add(sizes.clone());
        int[] mutationAllele = new int[end - first];
        for (int m = first; m < end; m++) {
            String state = state(derived, derivedOffsets, m);
            Integer id = alleles.get(state);
            if (id == null) {
                id = result.size();
                alleles.put(state, id);
                result.add(new int[sizes.length]);
            }
            mutationAllele[m - first] = id;
            int previous = mutParent[m] == -1 ? 0 : mutationAllele[mutParent[m] - first];
            if (id == previous) continue;
            for (int g = 0; g < sizes.length; g++) {
                int carriers = descendants[g][mutNode[m]];
                result.get(previous)[g] -= carriers;
                result.get(id)[g] += carriers;
            }
        }
        for (int[] row : result) {
            for (int count : row) require(count >= 0, "Mutation parents yield inconsistent site allele counts");
        }
        return result.toArray(new int[result.size()][]);
    }

    private static String state(byte[] data, int[] offsets, int row) {
        return new String(data, offsets[row], offsets[row + 1] - offsets[row], StandardCharsets.ISO_8859_1);
    }

    /** The underlying file is already closed by open after its selected columns have been loaded. */
    @Override public void close() { }
}
