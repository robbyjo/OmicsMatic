/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import java.util.regex.Pattern;

/**
 * P247 assembly annotation conversion, following locityper-bench ed5c5b4 hla/convert_annot.py.
 * Each sample supplies one or two ordered GTFs explicitly. Copy order and the order
 * of tied candidates are significant. An empty second map produces the same marker
 * as an absent second haplotype. A copy-count header alone contributes a gene.
 */
final class ImmuannotCalls {
    private ImmuannotCalls() {}

    /** Transcript counts refer to emitted copies, with each tied copy counted once
     * as ambiguous. Missing, unknown and haploid count output cells. Empty annotations
     * count supplied files with no gene entries, excluding omitted haplotypes. */
    record Stats(int samples, int rows, int transcripts, int ambiguous, int missing,
                 int unknown, int haploid, int emptyAnnotations) {}

    private static final String MISSING = "<MISSING>";
    private static final String UNKNOWN = "<UNKNOWN>";
    private static final String HAPLOID = "<HAPLOID>";
    private static final Pattern GENE = Pattern.compile("[a-zA-Z0-9_.-]+");
    private static final Pattern CANDIDATE = Pattern.compile("[a-zA-Z0-9_.-]+\\*([a-zA-Z0-9_.:-]+)");
    private static final Pattern ATTR = Pattern.compile("([a-zA-Z0-9_-]+)\\s+\"([^\"]+)\"\\s*;");
    private static final Pattern CONSENSUS = Pattern.compile("(?:^|;)\\s*consensus\\b");

    private static IOException invalid(long line, String detail) {
        return new IOException("Immuannot GTF line " + line + ". " + detail);
    }

    private static void header(Map<String,List<String>> genes, String line, long number) throws IOException {
        int colon = line.indexOf(':');
        if (colon < 0) throw invalid(number, "Missing copy-count gene list.");
        boolean absent = line.startsWith("## gene (copy num = 0):");
        for (String item : line.substring(colon + 1).split(",", -1)) {
            String gene = item.strip();
            if (!GENE.matcher(gene).matches()) throw invalid(number, "Invalid copy-count gene name.");
            genes.put(gene, absent ? List.of(MISSING) : new ArrayList<>());
        }
    }

    private static void transcript(Map<String,List<String>> genes, String fields, long number) throws IOException {
        String gene = null, consensus = null, alleles = null;
        var attributes = ATTR.matcher(fields);
        while (attributes.find()) {
            switch (attributes.group(1)) {
                case "gene_name" -> gene = attributes.group(2);
                case "consensus" -> consensus = attributes.group(2);
                case "alleles" -> alleles = attributes.group(2);
                default -> { /* Other annotations do not enter the comparison. */ }
            }
        }
        // C4 and other transcripts without an IPD consensus are ignored by the study.
        if (consensus == null) {
            if (CONSENSUS.matcher(fields).find()) throw invalid(number, "Malformed consensus attribute.");
            return;
        }
        if (consensus.indexOf(',') >= 0) throw invalid(number, "Expected one consensus per transcript.");
        if (gene == null || !GENE.matcher(gene).matches() || alleles == null)
            throw invalid(number, "A consensus requires gene_name and alleles attributes.");
        List<String> copies = genes.computeIfAbsent(gene, key -> new ArrayList<>());
        if (!copies.isEmpty() && copies.get(0).equals(MISSING))
            throw invalid(number, "Transcript conflicts with the zero-copy header.");
        StringBuilder series = new StringBuilder();
        for (String name : alleles.split(",", -1)) {
            var candidate = CANDIDATE.matcher(name.strip());
            if (!candidate.matches()) throw invalid(number, "Expected a comma-separated list of gene*allele values.");
            // Candidate prefixes may differ. The study retains only each allele series.
            if (!series.isEmpty()) series.append('|');
            series.append(candidate.group(1));
        }
        copies.add(series.toString());
    }

    private static Map<String,List<String>> parse(Path path) throws IOException {
        if (path == null || !Files.isRegularFile(path)) throw new IOException("Supply a readable annotation file.");
        var genes = new HashMap<String,List<String>>();
        try (var raw = new BufferedInputStream(Files.newInputStream(path))) {
            raw.mark(2);
            boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
            raw.reset();
            if (!gzip && path.getFileName().toString().endsWith(".gz"))
                throw new IOException("Expected gzip data in the compressed GTF.");
            try (var reader = new BufferedReader(new InputStreamReader(
                    gzip ? new RepeatGzip(raw, () -> {}) : raw, StandardCharsets.UTF_8.newDecoder()))) {
                long number = 0;
                String line;
                while ((line = reader.readLine()) != null) {
                    number++;
                    if (line.startsWith("## gene (copy num")) header(genes, line, number);
                    if (line.startsWith("#")) continue;
                    String[] fields = line.split("\t", -1);
                    if (fields.length != 9 || fields[2].isBlank())
                        throw invalid(number, "Expected nine tab-separated GTF fields including a feature type.");
                    if (fields[2].equals("transcript")) transcript(genes, fields[8], number);
                }
            }
        }
        return genes;
    }

    private static final class Totals {
        int rows, transcripts, ambiguous, missing, unknown, haploid, empty;

        String cell(List<String> copies) {
            if (copies == null || copies.isEmpty()) {
                unknown++;
                return UNKNOWN;
            }
            if (copies.get(0).equals(MISSING)) {
                missing++;
                return MISSING;
            }
            for (String copy : copies) {
                transcripts++;
                if (copy.indexOf('|') >= 0) ambiguous++;
            }
            return String.join(";", copies);
        }
    }

    static Stats convert(Map<String,List<Path>> samples, Path out) throws IOException {
        var totals = new Totals();
        for (String id : samples.keySet()) {
            if (id == null || id.isBlank() || id.chars().anyMatch(Character::isISOControl))
                throw new IOException("Expected a nonempty sample ID without control characters.");
            List<Path> files = samples.get(id);
            if (files == null || files.isEmpty() || files.size() > 2)
                throw new IOException("Supply one or two ordered annotations per sample.");
        }
        var writer = Files.newBufferedWriter(out, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        try (writer) {
            writer.write("gene\tsample\talleles1\talleles2\n");
            for (String id : new TreeSet<>(samples.keySet())) {
                List<Path> paths = samples.get(id);
                Map<String,List<String>> first = parse(paths.get(0));
                Map<String,List<String>> second = paths.size() == 2 ? parse(paths.get(1)) : Map.of();
                if (first.isEmpty()) totals.empty++;
                if (paths.size() == 2 && second.isEmpty()) totals.empty++;
                var genes = new TreeSet<>(first.keySet());
                genes.addAll(second.keySet());
                for (String gene : genes) {
                    String left = totals.cell(first.get(gene));
                    String right = second.isEmpty() ? HAPLOID : totals.cell(second.get(gene));
                    if (second.isEmpty()) totals.haploid++;
                    writer.write(gene + "\t" + id + "\t" + left + "\t" + right + "\n");
                    totals.rows++;
                }
            }
        } catch (IOException | RuntimeException failure) {
            try { Files.deleteIfExists(out); }
            catch (IOException cleanup) { failure.addSuppressed(cleanup); }
            throw failure;
        }
        return new Stats(samples.size(), totals.rows, totals.transcripts, totals.ambiguous,
                totals.missing, totals.unknown, totals.haploid, totals.empty);
    }
}
