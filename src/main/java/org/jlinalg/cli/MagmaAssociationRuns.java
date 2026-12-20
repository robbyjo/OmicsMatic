/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.InvalidPathException;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Select original MAGMA.Celltyping rows without interpreting or reformatting the estimates. */
final class MagmaAssociationRuns {
    private static final String HEADER = "factor\tmode\ttest_direction\tenrichment_mode\tpath";
    private static final Map<String, String> TYPES = Map.of("Linear", "COVAR", "Top 10%", "SET");
    private static final List<String> REQUIRED = List.of(
            "Celltype", "TYPE", "OBS_GENES", "BETA", "BETA_STD", "SE", "P", "EnrichmentMode", "input_level");

    private MagmaAssociationRuns() {}

    @FunctionalInterface
    interface Sink {
        void accept(String[] fields) throws IOException;
    }

    static void read(Path runs, Map<String, String> hashes, Sink sink) throws IOException {
        read(runs, hashes, Map.of(), sink);
    }

    static void read(Path runs, Map<String,String> hashes, Map<String,String> requiredModes, Sink sink) throws IOException {
        Path parent = runs.toAbsolutePath().getParent();
        var pairs = new HashSet<List<String>>();
        var settings = new HashMap<String, List<String>>();
        int level = 0;
        try (var in = Files.newBufferedReader(runs)) {
            if (!HEADER.equals(in.readLine()))
                throw new IOException("Expected tab-separated run manifest header " + HEADER);
            for (String line; (line = in.readLine()) != null;) {
                int run = pairs.size() + 1;
                String[] fields = line.split("\t", -1);
                if (fields.length != 5 || !plain(fields[0]) || !plain(fields[1]) || !plain(fields[2])
                        || !TYPES.containsKey(fields[3]) || !plain(fields[4]))
                    throw new IOException("Run " + run + " needs five fields and enrichment_mode Linear or Top 10%.");
                if (!pairs.add(List.of(fields[0], fields[1])))
                    throw new IOException("Duplicate factor and mode at run " + run + ".");
                if (!requiredModes.isEmpty() && !fields[3].equals(requiredModes.get(fields[1])))
                    throw new IOException("Run " + run + " enrichment_mode does not match the declared model " + fields[1]);
                var choice = List.of(fields[2], fields[3]);
                var previous = settings.putIfAbsent(fields[1], choice);
                if (previous != null && !previous.equals(choice))
                    throw new IOException("Keep test_direction and enrichment_mode consistent per mode. Check run " + run + ".");

                Path file;
                try {
                    file = parent.resolve(fields[4]);
                } catch (InvalidPathException invalid) {
                    throw new IOException("Invalid results.tsv path at run " + run + ".", invalid);
                }
                if (Files.notExists(file)) throw new NoSuchFileException(file.toString());
                if (!Files.isRegularFile(file)) throw new IOException("Supply a regular results.tsv file for run " + run + ".");
                String before = FollowupSupport.hash(file);
                level = select(file, run, fields, level, sink);
                if (!before.equals(FollowupSupport.hash(file)))
                    throw new IOException("Result changed while reading run " + run + ". Retry with stable input files.");
                hashes.put("run_" + run, before);
            }
        }
        if (pairs.isEmpty()) throw new IOException("Supply at least one association run.");
    }

    private static int select(Path file, int run, String[] manifest, int level, Sink sink) throws IOException {
        Set<String> cells = new HashSet<>();
        try (var in = Files.newBufferedReader(file)) {
            String first = in.readLine();
            if (first == null) throw new IOException("Empty result at run " + run + ".");
            String[] header = first.split("\t", -1);
            var columns = new HashMap<String, Integer>();
            for (int i = 0; i < header.length; i++) {
                if (!plain(header[i]) || columns.put(header[i], i) != null)
                    throw new IOException("Invalid or duplicate result column at run " + run + ".");
            }
            if (!columns.keySet().containsAll(REQUIRED))
                throw new IOException("Missing required MAGMA.Celltyping result column at run " + run + ".");
            int row = 1;
            for (String line; (line = in.readLine()) != null;) {
                row++;
                String[] values = line.split("\t", -1);
                if (values.length != header.length)
                    throw new IOException("Wrong field count in run " + run + " at line " + row + ".");
                String mode = values[columns.get("EnrichmentMode")];
                if (!TYPES.containsKey(mode))
                    throw new IOException("Unknown EnrichmentMode in run " + run + " at line " + row + ".");
                if (!manifest[3].equals(mode)) continue;
                if (!TYPES.get(mode).equals(values[columns.get("TYPE")]))
                    throw new IOException("TYPE disagrees with EnrichmentMode in run " + run + " at line " + row + ".");
                // The adapter's input_level identifies the source CTD. Its separate local level can be 1.
                String token = values[columns.get("input_level")];
                if (level == 0) {
                    try {
                        level = Integer.parseInt(token);
                    } catch (NumberFormatException e) {
                        throw new IOException("Invalid input_level in run " + run + " at line " + row + ".");
                    }
                }
                if (level < 1 || !Integer.toString(level).equals(token))
                    throw new IOException("Use one positive input_level across all selected results. Check run "
                            + run + " at line " + row + ".");
                String cell = values[columns.get("Celltype")];
                if (!plain(cell) || cell.equals("NA") || !cells.add(cell))
                    throw new IOException("Invalid or duplicate selected Celltype in run " + run + " at line " + row + ".");
                sink.accept(new String[]{manifest[0], manifest[1], cell, manifest[2], values[columns.get("OBS_GENES")],
                        values[columns.get("BETA")], values[columns.get("BETA_STD")], values[columns.get("SE")],
                        values[columns.get("P")]});
            }
        }
        if (cells.isEmpty()) throw new IOException("No " + manifest[3] + " results for run " + run + ".");
        return level;
    }

    private static boolean plain(String value) {
        return !value.isBlank() && value.equals(value.strip()) && !Character.isSpaceChar(value.charAt(0))
                && !Character.isSpaceChar(value.charAt(value.length() - 1))
                && value.chars().noneMatch(Character::isISOControl);
    }
}
