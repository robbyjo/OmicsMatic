/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Validate the no-unknown profile format emitted by sylph 0.6.1 (contain.rs). */
final class SylphProfiles {
    private SylphProfiles() { }

    private static final String[] COLUMNS = {
            "Sample_file", "Genome_file", "Taxonomic_abundance", "Sequence_abundance", "Adjusted_ANI",
            "Eff_cov", "ANI_5-95_percentile", "Eff_lambda", "Lambda_5-95_percentile", "Median_cov",
            "Mean_cov_geq1", "Containment_ind", "Naive_ANI", "kmers_reassigned", "Contig_name"
    };
    private static final String HEADER = String.join("\t", COLUMNS);
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern TWO = Pattern.compile("[0-9]+\\.[0-9]{2}");
    private static final Pattern THREE = Pattern.compile("[0-9]+\\.[0-9]{3}");
    private static final Pattern PERCENT = Pattern.compile("[0-9]{1,3}\\.[0-9]{4}");
    private static final long HUNDRED = 1_000_000L; // units of 0.0001 percentage points

    static long validate(Path raw, Map<String, Integer> expected, Path out) throws IOException {
        long total = 0;
        for (var entry : expected.entrySet()) {
            name(entry.getKey(), "expected Sample_file");
            if (entry.getValue() == null || entry.getValue() < 0)
                throw new IOException("Invalid detected genome count for " + entry.getKey());
            total += entry.getValue();
        }
        long rows = 0;
        var seen = new HashSet<String>();
        // sylph locks the writer for one sample at a time. Only the current block needs a genome set.
        Block block = null;
        try (var in = Files.newBufferedReader(raw);
             var abundance = Files.newBufferedWriter(out.resolve("abundance.tsv"), StandardOpenOption.CREATE_NEW)) {
            String header = in.readLine();
            if (total == 0 && header != null)
                throw new IOException("Expected an empty sylph file when no genomes passed.");
            if (total != 0 && !HEADER.equals(header))
                throw new IOException("Expected the 15-column sylph 0.6.1 profile header with Eff_cov. "
                        + "Check the version and omit -u.");
            abundance.write("sample_file\tgenome_file\ttaxonomic_abundance\tsequence_abundance\n");
            for (String line; (line = in.readLine()) != null;) {
                rows++;
                try {
                    String[] f = line.split("\t", -1);
                    if (f.length != COLUMNS.length) throw new IOException("Expected 15 tab-separated fields.");
                    if (block == null || !block.sample.equals(f[0])) {
                        if (block != null) block.finish();
                        name(f[0], COLUMNS[0]);
                        Integer count = expected.get(f[0]);
                        if (count == null) throw new IOException("Unknown Sample_file " + f[0]);
                        if (!seen.add(f[0])) throw new IOException("Repeated sample block for " + f[0]);
                        block = new Block(f[0], count);
                    }
                    block.accept(f);
                    abundance.write(f[0] + "\t" + f[1] + "\t" + f[2] + "\t" + f[3] + "\n");
                } catch (IOException ex) {
                    throw new IOException("sylph profile line " + (rows + 1) + ". " + ex.getMessage(), ex);
                }
            }
            if (block != null) block.finish();
        }
        try (var samples = Files.newBufferedWriter(out.resolve("samples.tsv"), StandardOpenOption.CREATE_NEW)) {
            samples.write("sample_file\tgenomes\tstatus\n");
            for (var entry : expected.entrySet()) {
                int count = entry.getValue();
                if (count > 0 && !seen.contains(entry.getKey()))
                    throw new IOException("Missing sylph profile for " + entry.getKey());
                samples.write(entry.getKey() + "\t" + count + (count == 0 ? "\tNO_RESULT\n" : "\tcompleted\n"));
            }
        }
        return rows;
    }

    private static final class Block {
        final String sample;
        final int expected;
        final Set<String> genomes = new HashSet<>();
        long taxonomic, sequence, previous = HUNDRED;

        Block(String sample, int expected) {
            this.sample = sample;
            this.expected = expected;
        }

        void accept(String[] f) throws IOException {
            name(f[1], COLUMNS[1]);
            if (!genomes.add(f[1])) throw new IOException("Duplicate Genome_file " + f[1] + " for " + sample);
            if (genomes.size() > expected) throw new IOException("Too many detected genomes for " + sample);
            long tax = percentage(f[2], 2);
            if (tax > previous) throw new IOException("Out-of-order Taxonomic_abundance for " + sample);
            previous = tax;
            taxonomic += tax;
            sequence += percentage(f[3], 3);
            if (decimal(f[4], TWO, 4) > 100) throw invalid(4);
            decimal(f[5], THREE, 5);
            interval(f[6], 6);
            if (!f[7].equals("LOW") && !f[7].equals("HIGH")) decimal(f[7], THREE, 7);
            interval(f[8], 8);
            if (integer(f[9], 9) == 0) throw invalid(9);
            decimal(f[10], THREE, 10);
            String[] pair = f[11].split("/", -1);
            if (pair.length != 2) throw invalid(11);
            long hits = integer(pair[0], 11), size = integer(pair[1], 11);
            if (hits == 0 || hits > size) throw invalid(11);
            if (decimal(f[12], TWO, 12) > 100) throw invalid(12);
            if (integer(f[13], 13) > size - hits) throw invalid(13);
            if (!f[14].isEmpty()) name(f[14], COLUMNS[14]);
        }

        void finish() throws IOException {
            if (genomes.size() != expected)
                throw new IOException("Expected " + expected + " detected genomes for " + sample
                        + ", found " + genomes.size());
            // Each independently rounded percentage can differ by half the last printed unit.
            if (2 * Math.abs(taxonomic - HUNDRED) > expected || 2 * Math.abs(sequence - HUNDRED) > expected)
                throw new IOException("Abundances for " + sample + " must each total 100% within printed rounding.");
        }
    }

    private static void name(String value, String field) throws IOException {
        if (value == null || value.isBlank() || value.chars().anyMatch(c -> Character.isISOControl(c) || c == '\ufffd'))
            throw new IOException("Blank or invalid " + field);
    }

    private static long percentage(String value, int index) throws IOException {
        if (!PERCENT.matcher(value).matches()) throw invalid(index);
        long units = Long.parseLong(value.replace(".", ""));
        if (units > HUNDRED) throw invalid(index);
        return units;
    }

    private static long integer(String value, int index) throws IOException {
        if (!INTEGER.matcher(value).matches()) throw invalid(index);
        try {
            return Long.parseLong(value);
        } catch (NumberFormatException ex) {
            throw invalid(index);
        }
    }

    private static double decimal(String value, Pattern format, int index) throws IOException {
        if (!format.matcher(value).matches()) throw invalid(index);
        double result = Double.parseDouble(value);
        if (!Double.isFinite(result)) throw invalid(index);
        return result;
    }

    private static void interval(String value, int index) throws IOException {
        if (value.equals("NA-NA")) return;
        // Unlike Adjusted_ANI, the bootstrap ANI interval is printed without clipping at 100.
        String[] bounds = value.split("-", -1);
        if (bounds.length != 2 || decimal(bounds[0], TWO, index) > decimal(bounds[1], TWO, index))
            throw invalid(index);
    }

    private static IOException invalid(int index) {
        return new IOException("Invalid " + COLUMNS[index] + " in sylph 0.6.1 profile.");
    }
}
