/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** P027, RIP_seq_targets.R, calc_enrich_pc and ranked_final over the supplied genes. */
final class ClapEnrichment {
    private ClapEnrichment() {}

    private static final String GEO = "chrom\tstart\tend\twindow_label\tscore\tstrand\tnum_overlap"
            + "\tbp_covered\tlength\tcoverage_fraction";
    private static final String NATIVE = "chrom\tstart\tend\tgene\treads";
    private static final String[] PAIRS = {"nt1", "nt2", "F1", "F2"};
    private static final String[] SAMPLES = {"ntinput1", "ntinput2", "Finput1", "Finput2",
            "ntip1", "ntip2", "Fip1", "Fip2"};

    private static final class Gene {
        final String chrom, strand;
        final long[] counts = new long[SAMPLES.length];
        int end, ordinal;

        Gene(String chrom, String strand) {
            this.chrom = chrom;
            this.strand = strand;
        }
    }

    private static int integer(String field, long line) throws IOException {
        if (field.isEmpty()) throw new IOException("Missing integer at line " + line);
        int n = 0;
        for (int i = 0; i < field.length(); i++) {
            int d = field.charAt(i) - '0';
            if (d < 0 || d > 9 || n > (Integer.MAX_VALUE - d) / 10)
                throw new IOException("Expected a nonnegative 32-bit integer at line " + line);
            n = 10 * n + d;
        }
        return n;
    }

    private static String identifier(String value, long line) throws IOException {
        if (value.isBlank() || !value.strip().equals(value) || value.indexOf('\0') >= 0)
            throw new IOException("Missing or padded window identifier at line " + line);
        return value;
    }

    // The first library supplies the identity of each window. Gene IDs may themselves contain "_win".
    private static Gene window(String[] f, boolean geo, long line, Map<String, Gene> genes) throws IOException {
        String chrom = identifier(f[0], line);
        int start = integer(f[1], line), end = integer(f[2], line);
        if (end <= start || end - start > 100)
            throw new IOException("Expected a 1 to 100 nt window at line " + line);
        String id = f[3], strand = "";
        int ordinal = 0;
        if (geo) {
            int marker = id.lastIndexOf("_win");
            if (marker < 1) throw new IOException("Expected gene_winN at line " + line);
            ordinal = integer(id.substring(marker + 4), line);
            id = id.substring(0, marker);
            strand = f[5];
            if (!strand.equals("+") && !strand.equals("-") && !strand.equals("."))
                throw new IOException("Invalid strand at line " + line);
            if (f[4].isBlank()) throw new IOException("Missing window score at line " + line);
        }
        identifier(id, line);
        Gene gene = genes.get(id);
        if (gene == null) {
            gene = new Gene(chrom, strand);
            genes.put(id, gene);
        }
        if (!gene.chrom.equals(chrom) || !gene.strand.equals(strand) || start < gene.end
                || (geo && ordinal <= gene.ordinal))
            throw new IOException("Inconsistent, duplicated or unordered gene windows at line " + line);
        gene.ordinal = ordinal;
        gene.end = end;
        return gene;
    }

    private static int count(String[] f, boolean geo, long line) throws IOException {
        if (!geo) return integer(f[4], line);
        int reads = integer(f[6], line), covered = integer(f[7], line), length = integer(f[8], line);
        double fraction;
        try {
            fraction = Double.parseDouble(f[9]);
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid coverage fraction at line " + line, ex);
        }
        // GEO stores seven decimal places. The overlap count, not the covered bases, feeds enrichment.
        if (length != integer(f[2], line) - integer(f[1], line) || covered > length
                || (reads == 0) != (covered == 0) || !Double.isFinite(fraction)
                || fraction < 0 || fraction > 1 || Math.abs(fraction - (double) covered / length) > 1.1e-7)
            throw new IOException("Inconsistent coverage fields at line " + line);
        return reads;
    }

    private static long aggregate(List<BufferedReader> readers, Map<String, Gene> genes) throws IOException {
        String header = readers.get(0).readLine();
        boolean geo = GEO.equals(header);
        if (!geo && !NATIVE.equals(header))
            throw new IOException("Expected a GSE288885 coverage header or a native windows.tsv header");
        for (int j = 1; j < readers.size(); j++)
            if (!header.equals(readers.get(j).readLine()))
                throw new IOException("Use the same window table format for all eight libraries");
        int width = geo ? 10 : 5;
        long line = 1;
        while (true) {
            String first = readers.get(0).readLine();
            line++;
            Gene gene = null;
            String[] key = null;
            for (int j = 0; j < readers.size(); j++) {
                String row = j == 0 ? first : readers.get(j).readLine();
                if ((first == null) != (row == null))
                    throw new IOException("Different numbers of windows at line " + line + " in " + SAMPLES[j]);
                if (row == null) continue;
                String[] fields = row.split("\t", -1);
                if (fields.length != width)
                    throw new IOException("Unexpected field count at line " + line + " in " + SAMPLES[j]);
                if (j == 0) {
                    key = fields;
                    gene = window(fields, geo, line, genes);
                } else if (!Arrays.equals(key, 0, geo ? 6 : 4, fields, 0, geo ? 6 : 4)) {
                    throw new IOException("Window mismatch at line " + line + " in " + SAMPLES[j]
                            + ". Supply the same coordinates, identifiers and order for every library");
                }
                gene.counts[j] += count(fields, geo, line);
                // DESeqDataSetFromMatrix coerces the pseudocount-adjusted values to R integers.
                if (gene.counts[j] >= Integer.MAX_VALUE)
                    throw new IOException("Gene count plus one exceeds the DESeq2 integer range at line " + line);
            }
            if (first == null) return line - 2;
        }
    }

    private static long read(List<Path> tables, Map<String, Gene> genes) throws IOException {
        if (tables.size() != SAMPLES.length)
            throw new IOException("Provide exactly eight window tables in GSM9101487 through GSM9101494 order");
        try (BufferedReader a = FollowupSupport.textReader(tables.get(0));
             BufferedReader b = FollowupSupport.textReader(tables.get(1));
             BufferedReader c = FollowupSupport.textReader(tables.get(2));
             BufferedReader d = FollowupSupport.textReader(tables.get(3));
             BufferedReader e = FollowupSupport.textReader(tables.get(4));
             BufferedReader f = FollowupSupport.textReader(tables.get(5));
             BufferedReader g = FollowupSupport.textReader(tables.get(6));
             BufferedReader h = FollowupSupport.textReader(tables.get(7))) {
            return aggregate(List.of(a, b, c, d, e, f, g, h), genes);
        }
    }

    private static double factor(double[] logs) {
        Arrays.sort(logs);
        int n = logs.length;
        return Math.exp((logs[(n - 1) / 2] + logs[n / 2]) / 2);
    }

    // Four independent two-column DESeq2 ratio fits, including zero-count genes after adding one.
    private static double[] factors(Map<String, Gene> genes) {
        double[] factors = new double[SAMPLES.length];
        double[] input = new double[genes.size()], ip = new double[genes.size()];
        for (int j = 0; j < PAIRS.length; j++) {
            int i = 0;
            for (Gene gene : genes.values()) {
                double a = Math.log(gene.counts[j] + 1.0);
                double b = Math.log(gene.counts[j + 4] + 1.0);
                double mean = (a + b) / 2;
                input[i] = a - mean;
                ip[i++] = b - mean;
            }
            factors[j] = factor(input);
            factors[j + 4] = factor(ip);
        }
        return factors;
    }

    private static double concordance(double a, double b) {
        double log2 = Math.log(2);
        return Math.max(0, 1 - Math.abs(Math.log(a) / log2 - Math.log(b) / log2));
    }

    private static long write(Path dest, Map<String, Gene> genes, double[] sizes) throws IOException {
        try (var out = Files.newBufferedWriter(dest.resolve("size-factors.tsv"))) {
            out.write("pair\tinput_factor\tip_factor\n");
            for (int j = 0; j < PAIRS.length; j++)
                out.write(PAIRS[j] + "\t" + sizes[j] + "\t" + sizes[j + 4] + "\n");
        }
        long passes = 0;
        try (var out = Files.newBufferedWriter(dest.resolve("enrichment.tsv"))) {
            out.write("gene");
            for (String sample : SAMPLES) out.write("\t" + sample + "_count");
            for (String pair : PAIRS) out.write("\t" + pair + "_enrich");
            out.write("\tratio_F_nt\treproducibility\tfinal_score\tpasses\n");
            double[] e = new double[PAIRS.length];
            for (var entry : genes.entrySet()) {
                out.write(entry.getKey());
                long[] counts = entry.getValue().counts;
                for (long value : counts) out.write("\t" + value);
                for (int j = 0; j < PAIRS.length; j++) {
                    double input = (counts[j] + 1.0) / sizes[j];
                    double ip = (counts[j + 4] + 1.0) / sizes[j + 4];
                    e[j] = ip / input;
                    out.write("\t" + e[j]);
                }
                double ratio = ((e[2] + e[3]) / 2) / ((e[0] + e[1]) / 2);
                double reproducibility = concordance(e[0], e[1]) * concordance(e[2], e[3]);
                boolean pass = ratio > 2 && reproducibility > 0.55;
                if (pass) passes++;
                out.write("\t" + ratio + "\t" + reproducibility + "\t" + ratio * reproducibility
                        + "\t" + pass + "\n");
            }
        }
        return passes;
    }

    static Map<String, Long> run(List<Path> tables, Path dest, List<String> warnings) throws IOException {
        var genes = new LinkedHashMap<String, Gene>();
        long windows = read(tables, genes);
        if (genes.isEmpty()) throw new IOException("No windows supplied. Size factors require at least one gene");
        long passes = write(dest, genes, factors(genes));
        warnings.add("WARNING. Check library order against GSM9101487 through GSM9101494. "
                + "Window overlaps can count the same read more than once per gene.");
        warnings.add("WARNING. RIP_seq_targets.R uses a pseudocount of one and four pairwise DESeq2 fits. "
                + "The manuscript describes total-read normalization. Confirm the intended analysis.");
        warnings.add("WARNING. All supplied genes enter each fit. The authors' filtered gene set is unspecified. "
                + "Treat passes as threshold checks only. The separate limma input is undefined. No P values computed.");
        var totals = new LinkedHashMap<String, Long>();
        totals.put("windows", windows);
        totals.put("output_rows", (long) genes.size());
        totals.put("passes", passes);
        return totals;
    }
}
