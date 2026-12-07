/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Resolve each cohort's matching summary, marker index and per-gene LD prefix in source order. */
final class MetaSaigeInputs {
    static final String HEADER = "gwas\tmarker_info\tld_prefix";
    private MetaSaigeInputs() {}

    static Path file(Path p, String role) throws IOException {
        p = p.toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new NoSuchFileException(role + " needs a readable file at " + p);
        return p;
    }

    static Set<String> csv(String value, String label) {
        Set<String> entries = new java.util.LinkedHashSet<>();
        for (String x : value.split(",", -1)) {
            if (x.isBlank() || !x.equals(x.trim()) || x.chars().anyMatch(Character::isISOControl) || !entries.add(x))
                throw new IllegalArgumentException("Empty, duplicate or malformed " + label + " entry in " + value);
        }
        return entries;
    }

    static List<Double> maf(String value) {
        List<Double> values = new ArrayList<>();
        for (String entry : csv(value, "--maf")) {
            double frequency = Double.parseDouble(entry);
            if (!(frequency > 0 && frequency <= 0.5) || values.contains(frequency))
                throw new IllegalArgumentException("Each --maf must be distinct and in (0, 0.5]");
            values.add(frequency);
        }
        return values;
    }

    static int prepareCohorts(Path manifest, Path stage, Map<String,Object> record, List<String> warnings) throws IOException {
        List<String> normalized = new ArrayList<>();
        List<Map<String,Object>> hashes = new ArrayList<>();
        Set<Path> priorSummaries = new HashSet<>();
        try (var reader = Files.newBufferedReader(manifest)) {
            String header = reader.readLine();
            boolean ancestry = (HEADER + "\tancestry").equals(header);
            if (!ancestry && !HEADER.equals(header)) throw new IOException("Cohort TSV header must be " + HEADER + " optionally followed by ancestry");
            normalized.add(header);
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length != (ancestry ? 4 : 3) || java.util.Arrays.stream(fields).anyMatch(String::isBlank))
                    throw new IOException("Empty field or incorrect width on cohort TSV line " + (normalized.size() + 1));
                Path parent = manifest.getParent();
                Path gwas = file(parent.resolve(fields[0]), "Cohort GWAS summary");
                Path marker = file(parent.resolve(fields[1]), "Cohort marker info");
                if (!priorSummaries.add(gwas)) warnings.add("Multiple cohort rows use " + gwas + ". Check that cohorts represent independent samples.");
                // A directory-only prefix is valid: its gene files are named GENE.txt.
                String prefix = parent.resolve(fields[2]).toAbsolutePath().normalize().toString();
                if (fields[2].endsWith("/") || fields[2].endsWith(java.io.File.separator)) {
                    if (!prefix.endsWith(java.io.File.separator)) prefix += java.io.File.separator;
                }
                Path directory = Path.of(prefix + "GENE.txt").getParent();
                if (!Files.isDirectory(directory)) throw new NoSuchFileException("Restore the per-gene LD files under " + directory);
                fields[0] = gwas.toString();
                fields[1] = marker.toString();
                fields[2] = prefix;
                if (ancestry && !fields[3].matches("[1-9][0-9]*")) throw new IOException("Expected a positive integer ancestry on cohort TSV line " + (normalized.size() + 1));
                if (ancestry) Integer.parseInt(fields[3]);
                normalized.add(String.join("\t", fields));
                Map<String,Object> row = new LinkedHashMap<>();
                row.put("gwas", fields[0]);
                row.put("gwas_sha256", FollowupSupport.hash(gwas));
                row.put("marker_info", fields[1]);
                row.put("marker_info_sha256", FollowupSupport.hash(marker));
                row.put("ld_prefix", prefix);
                if (ancestry) row.put("ancestry", fields[3]);
                hashes.add(row);
            }
        }
        if (hashes.isEmpty()) throw new IOException("Cohort TSV contains no cohorts");
        Files.write(stage.resolve("cohorts.tsv"), normalized);
        record.put("cohort_files", hashes);
        record.put("cohort_manifest_sha256", FollowupSupport.hash(manifest));
        return hashes.size();
    }
}
