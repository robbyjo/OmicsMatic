/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;

final class BallgownTables {
    private BallgownTables() {}

    static final List<String> TRANSCRIPT = List.of("t_id","chr","strand","start","end","t_name","num_exons",
            "length","gene_id","gene_name","cov","FPKM");
    static final List<String> EXON = List.of("e_id","chr","strand","start","end","rcount","ucount",
            "mrcount","cov","cov_sd","mcov","mcov_sd");
    static final List<String> INTRON_FIELDS = List.of("i_id","chr","strand","start","end","rcount","ucount","mrcount");
    record Span(String chr, String strand, int start, int end) implements Comparable<Span> {
        long width() { return 1L + end - start; }
        @Override public int compareTo(Span other) {
            int c = chr.compareTo(other.chr);
            if (c == 0) c = strand.compareTo(other.strand);
            if (c == 0) c = Integer.compare(start,other.start);
            if (c == 0) c = Integer.compare(end,other.end);
            return c;
        }
    }

    record Feature(int id, Span span, String name, int exonCount, int length, String gene, String symbol) {
        boolean matches(Feature other) {
            return span.equals(other.span) && name.equals(other.name) && gene.equals(other.gene)
                    && exonCount == other.exonCount;
        }
    }

    @FunctionalInterface interface Rows { void accept(String[] row) throws IOException; }

    static void read(Path file, List<String> header, Map<String,String> hashes, Rows callback) throws Exception {
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        try (var stream = new DigestInputStream(Files.newInputStream(file),digest);
             var input = new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8.newDecoder()))) {
            if (!String.join("\t",header).equals(input.readLine()))
                throw new IOException("Unexpected " + file.getFileName() + " header; expected " + String.join(", ",header));
            String line;
            int row = 1;
            while ((line=input.readLine()) != null) {
                row++;
                if (line.isEmpty()) continue;
                String[] fields = line.split("\t",-1);
                if (fields.length != header.size()) throw new IOException("Wrong field count in " + file + " row " + row);
                try { callback.accept(fields); }
                catch (IllegalArgumentException | IOException ex) {
                    throw new IOException(file + " row " + row + ": " + ex.getMessage(),ex);
                }
            }
        }
        hashes.put(file.getFileName().toString(),HexFormat.of().formatHex(digest.digest()));
    }

    static int positive(String s, String field) throws IOException {
        try {
            int value = Integer.parseInt(s);
            if (value > 0) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a positive integer " + field + ", found '" + s + "'");
    }

    static Span span(String[] f) throws IOException {
        String strand = f[2].equals(".") ? "*" : f[2];
        int start = positive(f[3],"start");
        int end = positive(f[4],"end");
        if (f[1].isBlank() || !Set.of("*","+","-").contains(strand) || end < start)
            throw new IOException("Invalid chromosome, strand, or 1-based inclusive range");
        return new Span(f[1],strand,start,end);
    }

    static Feature feature(String[] f, boolean transcript) throws IOException {
        int id=positive(f[0],"feature ID");
        if (!transcript) return new Feature(id,span(f),"",0,0,"","");
        return new Feature(id,span(f),f[5],positive(f[6],"num_exons"),positive(f[7],"length"),f[8],f[9]);
    }

    static double measurement(String raw,String measure) throws IOException {
        String s = raw.strip();
        if (s.isEmpty() || s.equals("NA")) return Double.NaN;
        try {
            if (measure.equals("rcount") || measure.equals("ucount")) return Integer.parseInt(s);
            return switch (s) {
                case "Inf","+Inf" -> Double.POSITIVE_INFINITY;
                case "-Inf" -> Double.NEGATIVE_INFINITY;
                default -> Double.parseDouble(s);
            };
        } catch (NumberFormatException e) {
            throw new IOException("Invalid " + measure + " measurement '" + s + "'");
        }
    }

    static String render(double x) {
        if (Double.isNaN(x)) return "NA";
        if (x == Double.POSITIVE_INFINITY) return "Inf";
        if (x == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(x);
    }
}
