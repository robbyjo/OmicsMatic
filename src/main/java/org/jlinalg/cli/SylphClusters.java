/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;
import java.util.regex.Pattern;

/** P054, 03_genome_quantification.R, through the positive-cell dRep summary (s2). */
final class SylphClusters {
    private SylphClusters() { }

    private static final String PREFIX = "/projects/microflora_danica/data/sequencing/data_flat/trimmed/";
    private static final String SUFFIX = "_R1.fastq.gz";
    private static final Pattern ID = Pattern.compile("[A-Za-z0-9][A-Za-z0-9._-]*");
    private static final Pattern CLUSTER = Pattern.compile("[0-9]+_[0-9]+");
    private static final String[] RANKS = {"d__", "p__", "c__", "o__", "f__", "g__", "s__", "t__"};
    private static final long MAX_CELLS = 80_000_000L; // at most 640 MB of fixed-point sums

    static long aggregate(Path matrix, Path groups, Path out, List<String> warnings) throws IOException {
        Map<String, String> mapping = mapping(groups);
        var clusters = new TreeMap<String, long[]>();
        var samples = new TreeMap<String, Integer>();
        var clades = new HashSet<String>();
        var leaves = new HashSet<String>();
        long positive = 0;
        try (var in = Files.newBufferedReader(matrix)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty taxonomic abundance matrix.");
            String[] names = header.split("\t", -1);
            if (names.length < 2 || !names[0].equals("clade_name"))
                throw new IOException("Expected clade_name followed by P054 sample paths.");
            for (int i = 1; i < names.length; i++) {
                String name = names[i];
                if (!name.startsWith(PREFIX) || !name.endsWith(SUFFIX)
                        || name.length() <= PREFIX.length() + SUFFIX.length())
                    throw new IOException("Expected a P054 trimmed R1 sample path at column " + (i + 1));
                String id = name.substring(PREFIX.length(), name.length() - SUFFIX.length());
                if (!ID.matcher(id).matches() || id.contains("_R1.fastq.gz") || samples.put(id, i - 1) != null)
                    throw new IOException("Invalid or duplicate SeqId at column " + (i + 1) + ": " + id);
            }
            int row = 1;
            for (String line; (line = in.readLine()) != null;) {
                row++;
                int tab = line.indexOf('\t');
                if (tab <= 0) throw new IOException("Missing clade or values at matrix row " + row);
                String clade = line.substring(0, tab);
                if (!clades.add(clade)) throw new IOException("Duplicate clade_name at matrix row " + row);
                String genome = leaf(clade, row);
                long[] sums = null;
                if (genome != null) {
                    if (!leaves.add(genome)) throw new IOException("Repeated genome " + genome + " at matrix row " + row);
                    String cluster = mapping.get(genome);
                    if (cluster == null) throw new IOException("No bin mapping for " + genome + " at matrix row " + row);
                    if (!clusters.containsKey(cluster) && (clusters.size() + 1L) * samples.size() > MAX_CELLS)
                        throw new IOException("Too many cluster-by-sample cells. Split the matrix by sample columns.");
                    sums = clusters.computeIfAbsent(cluster, key -> new long[samples.size()]);
                }
                // Keep one wide row in memory. Avoid allocating a String for each of the many zero cells.
                int start = tab + 1;
                for (int i = 0; i < samples.size(); i++) {
                    int end = line.indexOf('\t', start);
                    if ((end < 0) != (i + 1 == samples.size()))
                        throw new IOException("Wrong field count at matrix row " + row);
                    if (end < 0) end = line.length();
                    if (!(end - start == 3 && line.startsWith("0.0", start))) {
                        long units = abundance(line, start, end, sums != null);
                        if (units < 0) throw new IOException("Invalid abundance at matrix row " + row + ", column "
                                + (i + 2) + ". Use nonnegative decimal percentages with up to four places for genomes.");
                        if (sums != null && units > 0) {
                            sums[i] += units;
                            positive++;
                        }
                    }
                    start = end + 1;
                }
            }
        }
        if (leaves.isEmpty()) throw new IOException("No P054 genome rows. Supply the uncollapsed t__ matrix.");
        long rows = 0;
        int active = 0;
        var observed = new BitSet(samples.size());
        try (var writer = Files.newBufferedWriter(out.resolve("clusters.tsv"), StandardOpenOption.CREATE_NEW)) {
            writer.write("secondary_cluster\tSeqId\tdrep_abundance\n");
            for (var entry : clusters.entrySet()) {
                long before = rows;
                for (var sample : samples.entrySet()) {
                    int i = sample.getValue();
                    long units = entry.getValue()[i];
                    if (units == 0) continue;
                    observed.set(i);
                    writer.write(entry.getKey() + "\t" + sample.getKey() + "\t"
                            + (units / 10000) + "." + Long.toString(10000 + units % 10000).substring(1) + "\n");
                    rows++;
                }
                if (rows > before) active++;
            }
        }
        int unused = mapping.size() - leaves.size();
        int empty = samples.size() - observed.cardinality();
        if (unused != 0) warnings.add(unused + " mapped genomes have no matrix row. Check the catalog version.");
        if (empty != 0) warnings.add(empty + " samples have no positive genome cells. Check the sample columns.");
        warnings.add("Only positive genome cells contribute. Percentages retain the original denominator. "
                + "This summary starts from exported taxonomic abundances.");
        Files.writeString(out.resolve("summary.tsv"), "metric\tvalue\n"
                + "samples\t" + samples.size() + "\nmapping_genomes\t" + mapping.size()
                + "\nmapping_clusters\t" + new HashSet<>(mapping.values()).size() + "\nclades\t" + clades.size()
                + "\nparent_clades\t" + (clades.size() - leaves.size()) + "\nleaf_genomes\t" + leaves.size()
                + "\nunused_genomes\t" + unused + "\npositive_leaf_cells\t" + positive
                + "\npositive_clusters\t" + active + "\npositive_cluster_cells\t" + rows
                + "\nempty_samples\t" + empty + "\n", StandardOpenOption.CREATE_NEW);
        return rows;
    }

    private static Map<String, String> mapping(Path groups) throws IOException {
        var result = new HashMap<String, String>();
        try (var in = Files.newBufferedReader(groups)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty dRep mapping.");
            var fields = Arrays.asList(header.split("\t", -1));
            int bin = fields.indexOf("bin"), primary = fields.indexOf("primary_cluster"),
                    secondary = fields.indexOf("secondary_cluster");
            if (bin < 0 || primary < 0 || secondary < 0 || fields.contains("")
                    || new HashSet<>(fields).size() != fields.size())
                throw new IOException("Expected distinct mapping columns including bin, primary_cluster and secondary_cluster.");
            int row = 1;
            for (String line; (line = in.readLine()) != null;) {
                row++;
                String[] cells = line.split("\t", -1);
                if (cells.length != fields.size() || !ID.matcher(cells[bin]).matches()
                        || !CLUSTER.matcher(cells[secondary]).matches()
                        || !cells[secondary].startsWith(cells[primary] + "_"))
                    throw new IOException("Invalid dRep mapping at row " + row);
                if (result.put(cells[bin], cells[secondary]) != null)
                    throw new IOException("Duplicate mapping for bin " + cells[bin]);
            }
        }
        if (result.isEmpty()) throw new IOException("No dRep mappings.");
        return result;
    }

    private static String leaf(String clade, int row) throws IOException {
        String[] parts = clade.split("\\|", -1);
        if (parts.length > RANKS.length) throw new IOException("Too many ranks at matrix row " + row);
        for (int i = 0; i < parts.length; i++) {
            if (!parts[i].startsWith(RANKS[i]) || !parts[i].equals(parts[i].strip()))
                throw new IOException("Invalid clade rank at matrix row " + row);
        }
        if (parts.length < RANKS.length) return null;
        String strain = parts[7];
        if (!strain.endsWith(".fa") || strain.length() <= 6)
            throw new IOException("Expected t__BIN.fa at matrix row " + row);
        String genome = strain.substring(3, strain.length() - 3);
        if (!ID.matcher(genome).matches() || genome.contains("t__") || genome.contains(".fa"))
            throw new IOException("Invalid genome ID at matrix row " + row);
        return genome;
    }

    // Genome percentages in the study export have four decimal places at most.
    // Parent rows can have floating-point tails. Validate their syntax but exclude them from all sums.
    private static long abundance(String line, int start, int end, boolean genome) {
        int decimals = -1;
        long units = 0;
        if (start == end) return -1;
        for (int i = start; i < end; i++) {
            char c = line.charAt(i);
            if (c == '.' && decimals < 0 && i > start) {
                decimals = 0;
            } else if (c >= '0' && c <= '9') {
                if (decimals < 4) units = units * 10 + c - '0';
                if (decimals >= 0) decimals++;
                if (units > 1_010_000) return -1;
            } else return -1;
        }
        if (decimals == 0 || (genome && decimals > 4)) return -1;
        for (int i = Math.max(0, decimals); i < 4; i++) units *= 10;
        return units <= (genome ? 1_000_000 : 1_010_000) ? units : -1;
    }
}
