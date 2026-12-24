/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.regex.Pattern;
import static org.jlinalg.xwas.LdscHeritability.MAXIMUM_ROWS;

/** Streaming TSV readers. Arrays use reference order and are shared read-only by pair fits. */
final class LdscBatchTables {
    private LdscBatchTables() { }

    record Reference(String[] snps, double[] ld, double[] weights, byte[] alleles, Map<String,Integer> index) { }
    record Trait(double[] z, double[] n, byte[] alleles, int outside) { }

    private static final Pattern DECIMAL = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static Reference reference(Path file) throws IOException {
        try (var reader = FollowupSupport.textReader(file)) {
            var table = new Table(file, reader);
            int chr = table.column("CHR"), snp = table.column("SNP"), bp = table.column("BP");
            int l2 = table.column("L2"), w = table.column("W_L2");
            boolean paired = table.columns.containsKey("A1") || table.columns.containsKey("A2");
            int a1 = paired ? table.column("A1") : -1, a2 = paired ? table.column("A2") : -1;

            var index = new HashMap<String,Integer>();
            String[] snps = new String[1024];
            double[] ld = new double[snps.length], weights = new double[snps.length];
            byte[] alleles = new byte[snps.length];
            int size = 0, lastChr = 0, lastBp = 0;
            while (table.next()) {
                if (size == MAXIMUM_ROWS) throw table.error("Reference exceeds " + MAXIMUM_ROWS + " rows");
                int chromosome = table.positiveInteger(chr), position = table.positiveInteger(bp);
                if (chromosome > 22) throw table.error("Require numeric autosomal CHR 1..22");
                if (chromosome < lastChr || (chromosome == lastChr && position < lastBp))
                    throw table.error("Reference must be ordered by CHR then BP");
                lastChr = chromosome;
                lastBp = position;
                String id = table.required(snp);
                if (index.putIfAbsent(id, size) != null) throw table.error("Duplicate reference SNP " + id);
                if (size == snps.length) {
                    int capacity = Math.min(size * 2, MAXIMUM_ROWS);
                    snps = Arrays.copyOf(snps, capacity);
                    ld = Arrays.copyOf(ld, capacity);
                    weights = Arrays.copyOf(weights, capacity);
                    alleles = Arrays.copyOf(alleles, capacity);
                }
                snps[size] = id;
                ld[size] = table.number(l2);
                weights[size] = table.number(w);
                if (paired) alleles[size] = table.alleles(a1, a2);
                size++;
            }
            if (size < 3) throw table.error("Reference requires at least three SNPs");
            return new Reference(Arrays.copyOf(snps, size), Arrays.copyOf(ld, size),
                    Arrays.copyOf(weights, size), Arrays.copyOf(alleles, size), Collections.unmodifiableMap(index));
        }
    }

    static Trait trait(Path file, Reference ref) throws IOException {
        return trait(file, ref, true);
    }

    // Univariate Hsq uses Z squared. Alleles are neither required nor filtered in this path.
    static Trait trait(Path file, Reference ref, boolean signed) throws IOException {
        try (var reader = FollowupSupport.textReader(file)) {
            var table = new Table(file, reader, !signed);
            int snp = table.column("SNP"), a1 = signed ? table.column("A1") : -1;
            int a2 = signed ? table.column("A2") : -1;
            int zColumn = table.column("Z"), nColumn = table.column("N");
            double[] z = new double[ref.snps.length], n = new double[z.length];
            byte[] alleles = new byte[z.length];
            // The allele vector tracks every on-panel ID, including invalid alleles.
            var outside = new HashSet<String>();
            while (table.next()) {
                String id = table.required(snp);
                double score = table.number(zColumn), sampleSize = table.number(nColumn);
                if (sampleSize <= 0) throw table.error("N must be positive");
                byte code = signed ? table.alleles(a1, a2) : 1;
                Integer i = ref.index.get(id);
                if (i == null) {
                    if (!outside.add(id)) throw table.error("Duplicate off-panel SNP " + id);
                } else {
                    if (alleles[i] != 0) throw table.error("Duplicate trait SNP " + id);
                    z[i] = score;
                    n[i] = sampleSize;
                    alleles[i] = code;
                }
            }
            if (table.line == 1) throw table.error("Trait contains no SNPs");
            return new Trait(z, n, alleles, outside.size());
        }
    }

    private static final class Table {
        final Path file;
        final boolean whitespace;
        final BufferedReader input;
        final Map<String,Integer> columns = new HashMap<>();
        final String[] names;
        long line = 1;
        String[] row;

        Table(Path file, BufferedReader input) throws IOException {
            this(file, input, false);
        }

        Table(Path file, BufferedReader input, boolean flexible) throws IOException {
            this.file = file;
            this.input = input;
            String header = input.readLine();
            if (header == null) throw error("Missing TSV header");
            if (header.startsWith("\ufeff")) header = header.substring(1);
            whitespace = flexible && !header.contains("\t");
            names = fields(header);
            for (int i = 0; i < names.length; i++) {
                if (names[i].isBlank()) throw error("Blank column name at column " + (i + 1));
                if (columns.putIfAbsent(names[i], i) != null) throw error("Duplicate column " + names[i]);
            }
        }

        IOException error(String reason) { return new IOException(file + ":" + line + ": " + reason); }

        int column(String name) throws IOException {
            Integer col = columns.get(name);
            if (col == null) throw error("Missing required column " + name);
            return col;
        }

        private String[] fields(String text) throws IOException {
            // textReader replaces malformed UTF-8. Never join IDs containing a replacement character.
            if (text.indexOf('\ufffd') >= 0) throw error("Invalid UTF-8 or replacement character");
            return whitespace ? text.strip().split("\\s+") : text.split("\t", -1);
        }

        boolean next() throws IOException {
            String text = input.readLine();
            if (text == null) return false;
            line++;
            row = fields(text);
            if (row.length != names.length) throw error("Expected " + names.length + " tab-separated fields, found " + row.length);
            return true;
        }

        String required(int col) throws IOException {
            String value = row[col];
            if (value.isBlank() || value.equals(".") || value.equals("NA"))
                throw error("Missing " + names[col]);
            return value;
        }

        int positiveInteger(int col) throws IOException {
            String value = required(col);
            try {
                int result = Integer.parseInt(value);
                if (result > 0) return result;
            } catch (NumberFormatException ignored) { }
            throw error("Expected a positive integer for " + names[col]);
        }

        double number(int col) throws IOException {
            String value = required(col);
            if (value.length() <= 256 && DECIMAL.matcher(value).matches()) {
                double d = Double.parseDouble(value);
                if (Double.isFinite(d) && (d != 0 || new java.math.BigDecimal(value).signum() == 0)) return d;
            }
            throw error("Expected a finite decimal for " + names[col]);
        }

        /**
         * Zero denotes an absent SNP or a reference lacking allele columns.
         * Blank, dot and NA are missing-field errors. Preserve non-SNP, lowercase
         * and identical alleles as -1 for the join audit. Encode palindromes
         * normally and leave orientation and strand policy to the caller.
         */
        byte alleles(int a1, int a2) throws IOException {
            String first = required(a1), second = required(a2);
            if (first.length() != 1 || second.length() != 1) return -1;
            int i = "ACGT".indexOf(first.charAt(0)), j = "ACGT".indexOf(second.charAt(0));
            return i < 0 || j < 0 || i == j ? -1 : (byte) (1 + 4 * i + j);
        }
    }
}
