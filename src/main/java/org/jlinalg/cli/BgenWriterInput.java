/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class BgenWriterInput {
    private BgenWriterInput() {}

    static String[] fields(String line) throws IOException {
        if (line == null) throw new IOException("Unexpected end of TSV");
        return line.split("\\t", -1);
    }

    static BufferedReader open(Path p, String header) throws IOException {
        var reader = FollowupSupport.textReader(p);
        if (!header.equals(reader.readLine())) {
            reader.close();
            throw new IOException(
                    "Expected header in " + p.getFileName() + ": " + header.replace('\t', ','));
        }
        return reader;
    }

    static String identifier(String s, String role) throws IOException {
        if (s.isBlank() || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Missing or invalid " + role);
        return s;
    }

    static long position(String word) throws IOException {
        long value = Long.parseLong(word);
        if (value < 0 || value > 0xffffffffL)
            throw new IOException("Coordinate outside unsigned 32-bit range: " + word);
        return value;
    }

    static List<String> samples(Path p) throws IOException {
        var ids = new LinkedHashSet<String>();
        try (var rows = open(p, "sample_id")) {
            String line;
            while ((line = rows.readLine()) != null)
                if (!ids.add(identifier(line, "sample_id")))
                    throw new IOException("Duplicate sample ID " + line);
        }
        if (ids.isEmpty()) throw new IOException("Empty sample table");
        return List.copyOf(ids);
    }

    static List<BgenLayout2.Variant> variants(Path p) throws IOException {
        var vars = new ArrayList<BgenLayout2.Variant>();
        var ids = new HashSet<String>();
        try (var rows = open(p, "variant_id\trsid\tchromosome\tposition\tallele1\tallele2")) {
            String line;
            while ((line = rows.readLine()) != null) {
                String[] v = fields(line);
                if (v.length != 6) throw new IOException("Expected six fields in variant table");
                if (!ids.add(identifier(v[0], "variant ID")))
                    throw new IOException("Duplicate variant ID " + v[0]);
                identifier(v[2], "chromosome");
                identifier(v[4], "allele1");
                identifier(v[5], "allele2");
                if (v[4].equals(v[5])) throw new IOException("Identical allele labels at " + v[0]);
                vars.add(new BgenLayout2.Variant(v[0], v[1], v[2], position(v[3]), v[4], v[5]));
            }
        }
        return vars;
    }

    static double probability(String v) {
        return Set.of("NA", "NaN", ".").contains(v) ? Double.NaN : Double.parseDouble(v);
    }

    record Gene(String key, BgenLayout2.Variant variant) {}

    static List<Gene> genes(Path p) throws IOException {
        var out = new ArrayList<Gene>();
        var keys = new HashSet<String>();
        var names = new HashSet<String>();
        try (var rows = open(p, "gene_id\tensembl_id\tchromosome\tstart\tend")) {
            String line;
            while ((line = rows.readLine()) != null) {
                String[] v = fields(line);
                if (v.length != 5)
                    throw new IOException("Expected five columns in gene coordinates");
                String key = identifier(v[0], "gene_id");
                String name = "pseudovariant_gene_" + identifier(v[1], "ensembl_id");
                if (!keys.add(key) || !names.add(name))
                    throw new IOException("Duplicate source or Ensembl gene ID: " + key);
                long start = position(v[3]), end = position(v[4]);
                if (end <= start)
                    throw new IOException(
                            "Provide a nonempty 0-based half-open gene interval for " + key);
                out.add(
                        new Gene(
                                key,
                                new BgenLayout2.Variant(
                                        name,
                                        name,
                                        identifier(v[2], "chromosome"),
                                        end - start,
                                        "A",
                                        "C")));
            }
        }
        if (out.isEmpty()) throw new IOException("Empty gene metadata");
        return out;
    }
}
