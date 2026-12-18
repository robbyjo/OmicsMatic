/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Compare a CheckM2 report with P054's mags_shallow_all.tsv by explicit bin identity. */
final class Checkm2Comparison {
    private Checkm2Comparison() { }

    private static final List<String> REFERENCE = List.of("bin", "Completeness_CheckM2", "Contamination_CheckM2",
            "Total_Contigs", "Genome_Size", "Contig_N50", "Max_Contig_Length");
    private static final List<String> MAPPING = List.of("Name", "bin");
    private static final String OUTPUT = "Name\tbin\tobserved_completeness\tpublished_completeness"
            + "\tdelta_completeness\tobserved_contamination\tpublished_contamination\tdelta_contamination"
            + "\tobserved_strict_pair\tpublished_strict_pair\tassembly_statistics_match\n";
    private static final Pattern SCORE = Pattern.compile("[0-9]+(?:\\.[0-9]+)?");
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");

    private record Published(BigDecimal completeness, BigDecimal contamination, long contigs, long size,
                             long n50, long maxContig) {
        boolean strictPair() {
            return completeness.compareTo(BigDecimal.valueOf(90)) > 0 && contamination.compareTo(BigDecimal.valueOf(5)) < 0;
        }

        boolean sameAssemblyStatistics(Checkm2Reports.Row observed) {
            return contigs == observed.contigs() && size == observed.genomeSize()
                    && n50 == observed.n50() && maxContig == observed.maxContig();
        }
    }

    @FunctionalInterface
    private interface Reader {
        void accept(String[] fields) throws IOException;
    }

    private static void read(Path file, List<String> required, boolean exactHeader, Reader reader) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Missing table header in " + file);
            String[] keys = header.split("\t", -1);
            Map<String, Integer> index = new HashMap<>();
            for (int i = 0; i < keys.length; i++) {
                if (invalidText(keys[i]) || index.putIfAbsent(keys[i], i) != null)
                    throw new IOException("Invalid or duplicate column in " + file + " at position " + (i + 1));
            }
            if (exactHeader && !header.equals(String.join("\t", required)))
                throw new IOException("Expected exactly Name and bin in the tab-separated mapping header");
            int[] columns = new int[required.size()];
            for (int i = 0; i < columns.length; i++) {
                String column = required.get(i);
                if (!index.containsKey(column)) throw new IOException("Missing " + column + " column in " + file);
                columns[i] = index.get(column);
            }
            long line = 1;
            for (String text; (text = in.readLine()) != null;) {
                line++;
                try {
                    String[] fields = text.split("\t", -1);
                    if (fields.length != keys.length)
                        throw new IOException("Expected " + keys.length + " tab-separated fields");
                    String[] selected = new String[columns.length];
                    for (int i = 0; i < columns.length; i++) selected[i] = fields[columns[i]];
                    reader.accept(selected);
                } catch (IOException ex) {
                    throw new IOException(file.getFileName() + " line " + line + ". " + ex.getMessage(), ex);
                }
            }
            if (line == 1) throw new IOException("No data rows in " + file);
        }
    }

    private static boolean invalidText(String text) {
        return text.isBlank() || text.chars().anyMatch(c -> Character.isISOControl(c) || c == '\ufffd');
    }

    private static String id(String text) throws IOException {
        if (text.contains("\"")) {
            if (text.length() < 2 || !text.startsWith("\"") || !text.endsWith("\""))
                throw new IOException("Malformed quoting in identifier");
            String inner = text.substring(1, text.length() - 1);
            if (inner.replace("\"\"", "").contains("\"")) throw new IOException("Unescaped quote in identifier");
            text = inner.replace("\"\"", "\"");
        }
        if (invalidText(text)) throw new IOException("Missing or invalid identifier");
        return text;
    }

    private static String quote(String text) {
        return text.contains("\"") ? "\"" + text.replace("\"", "\"\"") + "\"" : text;
    }

    private static BigDecimal score(String[] fields, int i) throws IOException {
        // The authors' two CheckM2 score columns contain nonnegative decimal values.
        if (!SCORE.matcher(fields[i]).matches()) throw new IOException("Invalid " + REFERENCE.get(i));
        BigDecimal value = new BigDecimal(fields[i]);
        if (i == 1 && value.compareTo(BigDecimal.valueOf(100)) > 0)
            throw new IOException("Completeness_CheckM2 exceeds 100");
        return value;
    }

    private static long count(String[] fields, int i) throws IOException {
        if (INTEGER.matcher(fields[i]).matches()) {
            try {
                long n = Long.parseLong(fields[i]);
                if (n > 0) return n;
            } catch (NumberFormatException ignored) {
                // Supply the source column name below.
            }
        }
        throw new IOException("Expected a positive integer for " + REFERENCE.get(i));
    }

    private static Map<String, Published> reference(Path file) throws IOException {
        Map<String, Published> bins = new HashMap<>();
        read(file, REFERENCE, false, f -> {
            String bin = id(f[0]);
            Published p = new Published(score(f, 1), score(f, 2), count(f, 3), count(f, 4), count(f, 5), count(f, 6));
            if (p.contigs > p.size || p.n50 > p.maxContig || p.maxContig > p.size)
                throw new IOException("Inconsistent assembly statistics for bin " + bin);
            if (bins.putIfAbsent(bin, p) != null) throw new IOException("Duplicate reference bin " + bin);
        });
        return bins;
    }

    private static Map<String, String> match(List<Checkm2Reports.Row> rows, Path mapping, Set<String> bins)
            throws IOException {
        if (rows.isEmpty()) throw new IOException("Supply a CheckM2 report containing at least one bin");
        Set<String> names = new HashSet<>();
        for (var row : rows) {
            if (invalidText(row.name()) || !names.add(row.name()))
                throw new IOException("Invalid or duplicate CheckM2 report name " + row.name());
        }
        Map<String, String> targets = new HashMap<>();
        if (mapping == null) {
            for (String name : names) targets.put(name, name);
        } else {
            Set<String> used = new HashSet<>();
            read(mapping, MAPPING, true, f -> {
                String name = id(f[0]), bin = id(f[1]);
                if (!names.contains(name)) throw new IOException("Unknown CheckM2 report name " + name);
                if (targets.putIfAbsent(name, bin) != null) throw new IOException("Duplicate mapping for " + name);
                if (!used.add(bin)) throw new IOException("Multiple report names mapped to bin " + bin);
            });
        }
        for (var row : rows) {
            String bin = targets.get(row.name());
            if (bin == null) throw new IOException("Missing mapping for CheckM2 name " + row.name());
            if (!bins.contains(bin)) throw new IOException("No published bin " + bin + " for " + row.name()
                    + ". Check the exact identifiers and Name-to-bin mapping.");
        }
        return targets;
    }

    static void write(Path stage, List<Checkm2Reports.Row> rows, Path reference, Path mapping, List<String> warnings)
            throws IOException {
        Map<String, Published> bins = reference(reference);
        Map<String, String> targets = match(rows, mapping, bins.keySet());
        long referenceStrict = bins.values().stream().filter(Published::strictPair).count();
        int sameScores = 0, sameStats = 0, changed = 0;
        try (var out = Files.newBufferedWriter(stage.resolve("comparison.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write(OUTPUT);
            for (var row : rows) {
                String bin = targets.get(row.name());
                Published p = bins.get(bin);
                BigDecimal dc = row.completeness().subtract(p.completeness);
                BigDecimal dt = row.contamination().subtract(p.contamination);
                boolean stats = p.sameAssemblyStatistics(row);
                if (dc.signum() == 0 && dt.signum() == 0) sameScores++;
                if (stats) sameStats++;
                if (row.strictPair() != p.strictPair()) changed++;
                out.write(String.join("\t", quote(row.name()), quote(bin), row.completeness().toString(),
                        p.completeness.toString(), dc.toString(), row.contamination().toString(),
                        p.contamination.toString(), dt.toString(), Boolean.toString(row.strictPair()),
                        Boolean.toString(p.strictPair()), Boolean.toString(stats)));
                out.write('\n');
            }
        }
        Files.writeString(stage.resolve("reference-summary.tsv"), "metric\tvalue\nreference_bins\t" + bins.size()
                + "\nreference_strict_pair\t" + referenceStrict + "\nmatched_bins\t" + rows.size()
                + "\nsame_scores\t" + sameScores + "\nsame_assembly_statistics\t" + sameStats
                + "\nchanged_strict_pair\t" + changed + "\n", StandardOpenOption.CREATE_NEW);
        if (sameScores < rows.size())
            warnings.add("WARNING. CheckM2 scores differ for " + (rows.size() - sameScores)
                    + " matched bins. Inspect comparison.tsv for observed minus published differences.");
        if (sameStats < rows.size())
            warnings.add("WARNING. Assembly statistics differ for " + (rows.size() - sameStats)
                    + " matched bins. Check input provenance before interpreting score differences.");
        if (changed != 0)
            warnings.add("WARNING. The strict numerical comparison changed for " + changed
                    + " matched bins. Review both reported scores in comparison.tsv.");
    }
}
