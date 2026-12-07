/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Reader for public Meta-SAIGE mask tables and the publication release's original results. */
final class MetaSaigeTables {
    private MetaSaigeTables() {}
    record Study(String phenotype, Path path) {}
    record Gene(String chromosome, String name) {}
    static final class Masks {
        final Map<String,Double> values = new LinkedHashMap<>();
        final Map<String,String> invalid = new LinkedHashMap<>();
        String invalidReported;
        boolean hasReported;
        double reported = Double.NaN;
    }

    static List<Study> studies(Map<String,String> options) throws IOException {
        if (options.containsKey("input") == options.containsKey("tables"))
            throw new IOException("Supply exactly one of --input and --tables");
        if (options.containsKey("input")) {
            Path input = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
            String name = options.getOrDefault("phenotype", input.getFileName().toString()
                    .replaceFirst("^meta_(.+)_all\\.txt(?:\\.gz)?$", "$1"));
            return List.of(new Study(label(name), input));
        }
        if (options.containsKey("phenotype")) throw new IOException("--phenotype is for single-file input");
        Path manifest = Path.of(FollowupSupport.required(options, "tables")).toAbsolutePath().normalize();
        List<Study> studies = new ArrayList<>();
        Set<String> phenotypes = new HashSet<>();
        try (BufferedReader reader = reader(manifest)) {
            if (!"phenotype\tfile".equals(reader.readLine()))
                throw new IOException("Table manifest must begin with phenotype and file, separated by a tab");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || fields[1].isBlank()) throw new IOException("Invalid manifest row: " + line);
                String phenotype = label(fields[0]);
                if (!phenotypes.add(phenotype)) throw new IOException("Duplicate phenotype in manifest: " + phenotype);
                studies.add(new Study(phenotype, manifest.getParent().resolve(fields[1]).normalize()));
            }
        }
        if (studies.isEmpty()) throw new IOException("Table manifest contains no phenotypes");
        return studies;
    }

    private static String label(String name) throws IOException {
        if (name.isBlank() || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Phenotype identifiers must be nonempty single TSV fields");
        return name;
    }

    private static BufferedReader reader(Path path) throws IOException {
        if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
        if (!Files.isRegularFile(path)) throw new IOException("Expected a regular file: " + path);
        return FollowupSupport.textReader(path);
    }

    private static int column(List<String> header, String name) throws IOException {
        int index = header.indexOf(name);
        if (index < 0) throw new IOException("Missing input column " + name);
        return index;
    }

    static double probability(String token) throws IOException {
        if (token.equals("NA") || token.equals("NaN") || token.isEmpty()) return Double.NaN;
        double p;
        try {
            p = Double.parseDouble(token);
            if (!Double.isFinite(p) || p < 0 || p > 1) throw new NumberFormatException();
            if (p == 0 || p == 1) {
                BigDecimal exact = new BigDecimal(token);
                if (exact.signum() < 0 || exact.compareTo(BigDecimal.ONE) > 0
                        || (p == 0 && exact.signum() != 0))
                    throw new IOException("P value is out of range or underflows double precision: " + token);
            }
        } catch (NumberFormatException bad) {
            throw new IOException("Invalid probability: " + token, bad);
        }
        return p;
    }

    static Map<Gene,Masks> read(Study study, String maskPColumn) throws IOException {
        Map<Gene,Masks> genes = new LinkedHashMap<>();
        try (BufferedReader reader = reader(study.path())) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Empty result table: " + study.path());
            List<String> header = List.of(line.split("\t", -1));
            if (new HashSet<>(header).size() != header.size()) throw new IOException("Duplicate header columns");
            int chromosome = column(header, "CHR");
            int gene = column(header, "GENE");
            int mask = column(header, header.contains("mask") ? "mask" : "Group");
            int p = column(header, header.contains("pval") ? "pval" : "Pval");
            int raw = maskPColumn == null ? p : column(header, maskPColumn);
            int number = 1;
            while ((line = reader.readLine()) != null) {
                ++number;
                String[] fields = line.split("\t", -1);
                if (fields.length != header.size() || fields[chromosome].isBlank() || fields[gene].isBlank()
                        || fields[mask].isBlank())
                    throw new IOException(study.path() + " line " + number + " has invalid fields");
                Gene key = new Gene(fields[chromosome], fields[gene]);
                Masks rows = genes.computeIfAbsent(key, unused -> new Masks());
                String group = fields[mask];
                if (group.equalsIgnoreCase("cauchy")) {
                    if (rows.hasReported) throw new IOException("Duplicate Cauchy row for " + key);
                    rows.hasReported = true;
                    try {
                        rows.reported = probability(fields[p]);
                    } catch (IOException invalid) {
                        rows.invalidReported = fields[p];
                    }
                } else {
                    if (rows.values.containsKey(group)) throw new IOException("Duplicate mask " + group + " for " + key);
                    double maskP = Double.NaN;
                    try {
                        maskP = probability(fields[raw]);
                    } catch (IOException invalid) {
                        rows.invalid.put(group, fields[raw]);
                    }
                    rows.values.put(group, maskP);
                }
            }
        }
        if (genes.isEmpty()) throw new IOException("Result table contains no gene rows: " + study.path());
        return genes;
    }
}
