/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.function.Consumer;

/** Read the original three headerless spectral-count tables and associate replicates by run ID. */
final class SaintExpressNativeInputs {
    private SaintExpressNativeInputs() {}

    record Pair(String bait, int preyIndex, int[] counts) {}
    record Matrix(List<String> preyIds, List<String> preyGenes, List<String> controlRuns,
                  Map<String,List<String>> baitTests, List<Pair> pairs, int[][] controls, int repeatedCells) {}
    private record Run(String bait, boolean control, int column) {}
    private record Key(int prey, String bait) {}

    static Matrix read(Path interactions, Path prey, Path bait) throws IOException {
        var ids = new ArrayList<String>();
        var genes = new ArrayList<String>();
        var preyIndex = new HashMap<String,Integer>();
        lines(prey, fields -> {
            if (fields.length > 3) throw new IllegalArgumentException("Expected prey ID, optional length or gene, and optional gene");
            if (preyIndex.putIfAbsent(fields[0],ids.size()) != null)
                throw new IllegalArgumentException("Duplicate prey ID " + fields[0]);
            String gene = "";
            if (fields.length == 2) gene = numeric(fields[1]) ? fields[0] : fields[1];
            if (fields.length == 3) {
                if (!numeric(fields[1])) throw new IllegalArgumentException("Expected a numeric prey length");
                gene = fields[2];
            }
            ids.add(fields[0]);
            genes.add(gene);
        });
        var controls = new ArrayList<String>();
        var tests = new TreeMap<String,List<String>>();
        var runs = new HashMap<String,Run>();
        lines(bait, fields -> {
            if (fields.length != 3 || !Set.of("C","T").contains(fields[2]))
                throw new IllegalArgumentException("Expected run, bait, and C or T");
            boolean control = fields[2].equals("C");
            List<String> group = control ? controls : tests.computeIfAbsent(fields[1], k -> new ArrayList<>());
            if (runs.putIfAbsent(fields[0],new Run(fields[1],control,group.size())) != null)
                throw new IllegalArgumentException("Duplicate run " + fields[0]);
            group.add(fields[0]);
            if (!control && group.size()>255) throw new IllegalArgumentException("3.6.1 stores test replicate counts in 8 bits; " + fields[1] + " exceeds 255");
        });
        if (ids.isEmpty() || controls.isEmpty() || tests.isEmpty())
            throw new IOException("Provide at least one prey, one test run and one control run");
        int[][] controlCounts = new int[ids.size()][controls.size()];
        var cells = new HashSet<Long>();
        var runIndex = new HashMap<String,Integer>();
        for (String run : runs.keySet()) runIndex.put(run,runIndex.size());
        var observed = new LinkedHashMap<Key,Pair>();
        int[] repeated = {0};
        lines(interactions, fields -> {
            if (fields.length != 4) throw new IllegalArgumentException("Expected run, bait, prey and spectral count");
            Run run = runs.get(fields[0]);
            Integer i = preyIndex.get(fields[2]);
            if (i == null || run == null || !run.bait.equals(fields[1]))
                throw new IllegalArgumentException("Unknown prey/run or bait disagrees with run manifest for " + fields[0] + "/" + fields[2]);
            double value = Double.parseDouble(fields[3]);
            if (!(value >= 0 && value <= 65535 && value == Math.rint(value)))
                throw new IllegalArgumentException("Spectral counts must be integers between 0 and 65535");
            long cell = ((long)i << 32) | runIndex.get(fields[0]);
            if (!cells.add(cell)) repeated[0]++;
            if (run.control) controlCounts[i][run.column] = (int)value;
            else {
                Pair pair = observed.computeIfAbsent(new Key(i,run.bait),
                        key -> new Pair(run.bait, i, new int[tests.get(run.bait).size()]));
                pair.counts[run.column] = run.bait.equals(genes.get(i)) ? 0 : (int)value;
            }
        });
        for (int[] row : controlCounts) checkTotal(row);
        for (Pair pair : observed.values()) checkTotal(pair.counts);
        return new Matrix(List.copyOf(ids),List.copyOf(genes),List.copyOf(controls),
                Collections.unmodifiableMap(tests),List.copyOf(observed.values()),controlCounts,repeated[0]);
    }

    private static void checkTotal(int[] counts) throws IOException {
        long sum = 0;
        for (int count : counts) sum += count;
        if (sum > 65535) throw new IOException("Spectral-count sum exceeds the 16-bit accumulator in release 3.6.1");
    }

    private static boolean numeric(String field) {
        try { return Double.isFinite(Double.parseDouble(field)); }
        catch (NumberFormatException e) { return false; }
    }

    private static void lines(Path path, Consumer<String[]> read) throws IOException {
        try (BufferedReader in = Files.newBufferedReader(path)) {
            String line;
            int n = 0;
            while ((line = in.readLine()) != null) {
                n++;
                if (line.isEmpty()) continue;
                try {
                    String[] fields = line.split("\\t",-1);
                    if (fields[0].isBlank()) throw new IllegalArgumentException("Missing ID");
                    read.accept(fields);
                } catch (IllegalArgumentException e) {
                    throw new IOException(path + ", line " + n + ": " + e.getMessage(), e);
                }
            }
        }
    }
}
