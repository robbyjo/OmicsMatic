/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.Reader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;
import javax.xml.stream.XMLStreamException;

/** Postprocessing of named fineSTRUCTURE partitions and all-versus-all copying counts. */
public final class FineStructurePosterior {
    private FineStructurePosterior() {}

    @FunctionalInterface
    public interface PartitionConsumer {
        /** Ordinals start at one; each member index refers to the supplied recipient roster. */
        void accept(long ordinal, int[][] populations) throws IOException;
    }

    @FunctionalInterface
    private interface CountsRow {
        void accept(int recipient, double[] values) throws IOException;
    }

    private static final Pattern FIELDS = Pattern.compile("[,\\s]+");

    private static String unquote(String text) {
        if (text.length() >= 2 && text.charAt(0) == '"' && text.charAt(text.length() - 1) == '"') {
            return text.substring(1, text.length() - 1);
        }
        return text;
    }

    /** Reads the canonical labeled square table. Calibration comments cancel in relative copying. */
    public static List<String> readCountsLabels(BufferedReader input) throws IOException {
        return readCounts(input, null, null);
    }

    private static List<String> readCounts(BufferedReader input, List<String> expected, CountsRow consumer)
            throws IOException {
        List<String> labels = null;
        int row = 0;
        for (String line; (line = input.readLine()) != null;) {
            String text = line.strip();
            if (text.startsWith("\uFEFF")) text = text.substring(1).strip();
            if (text.isEmpty() || text.startsWith("#")) continue;
            String[] fields = FIELDS.split(text);
            if (labels == null) {
                if (fields.length < 2) throw new IOException("Expected a header and labeled recipient/donor columns");
                var names = new ArrayList<String>(fields.length - 1);
                var seen = new HashSet<String>();
                for (int i = 1; i < fields.length; i++) {
                    String name = unquote(fields[i]);
                    if (name.isBlank() || !seen.add(name)) throw new IOException("Empty or duplicate donor label: " + name);
                    names.add(name);
                }
                labels = List.copyOf(names);
                if (expected != null && !expected.equals(labels)) throw new IOException("Copying-table roster changed");
                continue;
            }
            if (row >= labels.size() || fields.length != labels.size() + 1 ||
                    !unquote(fields[0]).equals(labels.get(row))) {
                throw new IOException("Expected matching recipient and donor labels in square copying table at row " + (row + 1));
            }
            double[] values = consumer == null ? null : new double[labels.size()];
            for (int j = 1; j < fields.length; j++) {
                double value;
                try {
                    value = Double.parseDouble(fields[j]);
                } catch (NumberFormatException invalid) {
                    throw new IOException("Nonnumeric copying count at recipient " + labels.get(row), invalid);
                }
                if (!Double.isFinite(value) || value < 0) throw new IOException("Invalid copying count at recipient " + labels.get(row));
                if (values != null) values[j - 1] = value;
            }
            if (consumer != null) consumer.accept(row, values);
            row++;
        }
        if (labels == null || row != labels.size()) throw new IOException("Missing rows in labeled square copying table");
        return labels;
    }

    private static int[][] partition(String text, Map<String,Integer> indices) throws IOException {
        var groups = new ArrayList<int[]>();
        boolean[] seen = new boolean[indices.size()];
        int members = 0;
        int pos = 0;
        while (pos < text.length()) {
            if (Character.isWhitespace(text.charAt(pos))) { pos++; continue; }
            if (text.charAt(pos) != '(') throw new IOException("Expected a parenthesized fineSTRUCTURE population");
            int end = text.indexOf(')', pos + 1);
            if (end < 0) throw new IOException("Unclosed fineSTRUCTURE population");
            String[] names = text.substring(pos + 1, end).split(",", -1);
            int[] group = new int[names.length];
            for (int i = 0; i < names.length; i++) {
                String name = names[i].strip();
                Integer index = indices.get(name);
                if (index == null) throw new IOException("Unknown or empty individual in partition: " + name);
                if (seen[index]) throw new IOException("Repeated individual in partition: " + name);
                seen[index] = true;
                group[i] = index;
                members++;
            }
            groups.add(group);
            pos = end + 1;
        }
        if (members != indices.size()) throw new IOException("Partition contains " + members + " of " + indices.size() + " individuals");
        return groups.toArray(int[][]::new);
    }

    /** Streams complete saved Iteration records without repeating the run's burn-in or thinning. */
    public static long readPartitions(Reader input, List<String> labels, PartitionConsumer consumer) throws IOException {
        var indices = new HashMap<String,Integer>();
        for (int i = 0; i < labels.size(); i++) {
            if (indices.put(labels.get(i), i) != null) throw new IOException("Duplicate recipient: " + labels.get(i));
        }
        if (indices.isEmpty()) throw new IOException("Empty recipient roster");
        var factory = XMLInputFactory.newFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD, false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES, false);
        int depth = 0;
        int iterationDepth = -1;
        int[][] groups = null;
        long records = 0;
        try {
            var xml = factory.createXMLStreamReader(input);
            try {
                while (xml.hasNext()) {
                    int event = xml.next();
                    if (event == XMLStreamConstants.DTD) throw new IOException("DTD declarations are unsupported in result XML");
                    if (event == XMLStreamConstants.START_ELEMENT) {
                        depth++;
                        String name = xml.getLocalName();
                        if (name.equals("Iteration")) {
                            if (iterationDepth != -1) throw new IOException("Nested fineSTRUCTURE iteration");
                            iterationDepth = depth;
                            groups = null;
                        } else if (name.equals("Pop") && iterationDepth >= 0 && depth == iterationDepth + 1) {
                            if (groups != null) throw new IOException("Multiple population assignments in iteration " + (records + 1));
                            groups = partition(xml.getElementText(), indices);
                            depth--; // getElementText consumed the Pop end tag.
                        }
                    } else if (event == XMLStreamConstants.END_ELEMENT) {
                        if (depth == iterationDepth) {
                            if (groups == null) throw new IOException("Missing Pop assignment in iteration " + (records + 1));
                            consumer.accept(++records, groups);
                            iterationDepth = -1;
                        }
                        depth--;
                    }
                }
            } finally {
                xml.close();
            }
        } catch (XMLStreamException invalid) {
            throw new IOException("Invalid fineSTRUCTURE result XML: " + invalid.getMessage(), invalid);
        }
        if (records == 0) throw new IOException("No saved fineSTRUCTURE iterations in input");
        return records;
    }

    public static final class Coincidence {
        private final long[][] pairs;
        private final long records;

        private Coincidence(long[][] pairs, long records) {
            this.pairs = pairs;
            this.records = records;
        }

        public long records() { return records; }

        public double probability(int i, int j) {
            return (double) pairs[Math.max(i, j)][Math.min(i, j)] / records;
        }
    }

    public static Coincidence coincidence(Reader input, List<String> labels) throws IOException {
        long[][] pairs = new long[labels.size()][];
        for (int i = 0; i < pairs.length; i++) pairs[i] = new long[i + 1];
        long records = readPartitions(input, labels, (ordinal, groups) -> {
            for (int[] group : groups) {
                for (int a = 0; a < group.length; a++) {
                    int i = group[a];
                    for (int b = 0; b <= a; b++) {
                        int j = group[b];
                        pairs[Math.max(i, j)][Math.min(i, j)]++;
                    }
                }
            }
        });
        return new Coincidence(pairs, records);
    }

    public record SelectedPartition(int[][] groups, long ordinal, long records) {}

    /** Multi-record inputs require an explicit saved ordinal; tree output commonly contains one state. */
    public static SelectedPartition select(Reader input, List<String> labels, Long ordinal) throws IOException {
        if (ordinal != null && ordinal < 1) throw new IOException("A saved record ordinal must be positive");
        long target = ordinal == null ? 1 : ordinal;
        int[][][] result = new int[1][][];
        long records = readPartitions(input, labels, (index, groups) -> {
            if (index == target) result[0] = groups;
        });
        if (ordinal == null && records > 1) throw new IOException("Multiple saved states: supply a 1-based record ordinal or a single-state tree");
        if (result[0] == null) throw new IOException("Requested record " + target + " exceeds the " + records + " saved states");
        return new SelectedPartition(result[0], target, records);
    }

    /** Relative copying divides the population flow by recipient total and available donor count. */
    public static double[][] relativeCopying(BufferedReader counts, List<String> labels, SelectedPartition selected)
            throws IOException {
        int[][] groups = selected.groups();
        int[] membership = new int[labels.size()];
        Arrays.fill(membership, -1);
        for (int g = 0; g < groups.length; g++) {
            for (int i : groups[g]) {
                if (i < 0 || i >= membership.length || membership[i] != -1) throw new IOException("Invalid population membership");
                membership[i] = g;
            }
        }
        for (int g : membership) if (g < 0) throw new IOException("Individual missing from copying-matrix partition");
        double[][] totals = new double[groups.length][groups.length];
        readCounts(counts, labels, (i, values) -> {
            double[] recipient = totals[membership[i]];
            for (int j = 0; j < values.length; j++) recipient[membership[j]] += values[j];
        });
        for (int i = 0; i < groups.length; i++) {
            double rowSum = 0;
            for (double x : totals[i]) rowSum += x;
            if (!Double.isFinite(rowSum)) throw new IOException("Overflow in copying total for group " + i);
            for (int j = 0; j < groups.length; j++) {
                int donors = groups[j].length - (i == j ? 1 : 0);
                totals[i][j] = rowSum == 0 || donors == 0 ? 0 : totals[i][j] / rowSum / donors;
            }
        }
        return totals;
    }
}
