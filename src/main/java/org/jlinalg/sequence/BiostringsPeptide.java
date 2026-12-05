/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import java.util.zip.GZIPInputStream;

/** All fixed, ungapped matches of a peptide in its supplied protein, in query and position order. */
public final class BiostringsPeptide {
    public static final String QUERIES = "query_id\tprotein_id\tpeptide";
    public static final String OUTPUT = "input_row\t" + QUERIES + "\tstart\tend\tstatus";

    private BiostringsPeptide() {}

    /** The caller owns the staging file and publishes it only after this method completes. */
    public static long locate(Path proteins, Path queries, Path stagedOutput) throws IOException {
        Map<String, String> sequences = readProteins(proteins);
        long count = 0;
        try (BufferedReader input = reader(queries);
             BufferedWriter output = Files.newBufferedWriter(stagedOutput, StandardCharsets.UTF_8)) {
            if (!QUERIES.equals(input.readLine())) {
                throw new IOException("Expected tab-separated query header " + QUERIES);
            }
            output.write(OUTPUT + "\n");
            for (String line; (line = input.readLine()) != null; ) {
                ++count;
                String[] fields = line.split("\t", -1);
                if (fields.length != 3 || fields[0].isBlank() || fields[1].isBlank()) {
                    throw new IOException("Expected query ID, protein ID and peptide at query row " + count);
                }
                String protein = sequences.get(fields[1]);
                if (protein == null) {
                    throw new IOException("Unknown target protein " + fields[1] + " at query row " + count);
                }
                String peptide = fields[2];
                if (!validSequence(peptide)) {
                    throw new IOException("Expected a nonempty uppercase amino acid sequence (A-Z or *) at query row " + count);
                }
                String prefix = count + "\t" + line + "\t";
                int start = protein.indexOf(peptide);
                if (start < 0) {
                    output.write(prefix + "\t\tunmatched\n");
                    continue;
                }
                boolean multiple = protein.indexOf(peptide, start + 1) >= 0;
                while (start >= 0) {
                    output.write(prefix + (start + 1) + "\t" + (start + peptide.length())
                            + (multiple ? "\tmultiple\n" : "\tmatched\n"));
                    start = protein.indexOf(peptide, start + 1);
                }
            }
        }
        return count;
    }

    private static Map<String, String> readProteins(Path fasta) throws IOException {
        Map<String, String> proteins = new HashMap<>();
        String id = null;
        StringBuilder residues = new StringBuilder();
        try (BufferedReader input = reader(fasta)) {
            for (String line; (line = input.readLine()) != null; ) {
                if (line.isBlank()) {
                    continue;
                }
                if (line.startsWith(">")) {
                    if (id != null) {
                        addProtein(proteins, id, residues);
                    }
                    String header = line.substring(1).strip();
                    if (header.isEmpty()) {
                        throw new IOException("A protein FASTA record has an empty identifier");
                    }
                    id = header.split("\\s+", 2)[0];
                    residues.setLength(0);
                } else {
                    if (id == null || !validSequence(line)) {
                        throw new IOException("Expected FASTA header and uppercase ungapped protein sequence (A-Z or *)");
                    }
                    residues.append(line);
                }
            }
        }
        if (id == null) {
            throw new IOException("Protein FASTA contains no records");
        }
        addProtein(proteins, id, residues);
        return proteins;
    }

    private static void addProtein(Map<String, String> proteins, String id, StringBuilder residues) throws IOException {
        if (residues.length() == 0 || proteins.putIfAbsent(id, residues.toString()) != null) {
            throw new IOException("Empty protein sequence or duplicate protein identifier: " + id);
        }
    }

    private static boolean validSequence(String value) {
        if (value.isEmpty()) {
            return false;
        }
        for (int i = 0; i < value.length(); ++i) {
            char symbol = value.charAt(i);
            if ((symbol < 'A' || symbol > 'Z') && symbol != '*') {
                return false;
            }
        }
        return true;
    }

    private static BufferedReader reader(Path file) throws IOException {
        InputStream raw = Files.newInputStream(file);
        try {
            InputStream decoded = file.toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw;
            return new BufferedReader(new InputStreamReader(decoded, StandardCharsets.UTF_8.newDecoder()));
        } catch (IOException failure) {
            raw.close();
            throw failure;
        }
    }
}
