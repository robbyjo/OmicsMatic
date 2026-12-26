/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Cross-check postprocess.py outputs against both corrected residue tables before publication. */
final class IntogenHotmapsResults {
    private IntogenHotmapsResults() {}

    private static final List<String> MTCO = List.of("HUGO Symbol", "Tumor Type",
            "Sequence Ontology Transcript", "CRAVAT Res", "Ref AA", "chromosome",
            "genomic position", "Min p-value", "q-value");
    private static final List<String> GENES = List.of("GENE", "Cancer_Type", "TOTAL_HSP",
            "TOTAL_RES_HSP", "MEDIAN_RES_HSP", "Min p-value", "q-value");

    private record Key(String gene, String transcript, int codon) {}
    private record Site(String aa, String chromosome, List<Integer> hg19, Score score) {}
    private record Score(double p, double q) {
        Score min(Score other) { return new Score(Math.min(p, other.p), Math.min(q, other.q)); }
        void compare(Score other, String label) throws IOException {
            if (!close(p, other.p) || !close(q, other.q)) throw invalid("P/Q mismatch for " + label);
        }
    }
    private static final class Gene {
        final Map<String,Score> transcripts = new HashMap<>();
        final List<Score> unclustered = new ArrayList<>();
        int significant;
        int clustered;
    }

    static Map<String,Object> check(Path genes, Path clusters, Path mtco, Path nativeCorrection,
                                    String cohort, List<String> warnings) throws IOException {
        try {
            var sites = new HashMap<Key,Site>();
            var groups = new HashMap<String,Gene>();
            compare(mtco, cohort, sites, groups, false);
            compare(nativeCorrection, cohort, sites, null, false);
            int n = checkGenes(genes, cohort, groups, warnings);
            int mapped = blankClusters(clusters) ? 0 : compare(clusters, cohort, sites, null, true);
            int lost = sites.size() - mapped;
            if (sites.isEmpty())
                warnings.add("Empty HotMAPS correction and gene tables. Do not use for downstream fitting.");
            if (lost > 0)
                warnings.add("HotMAPS omitted " + lost + " of " + sites.size() + " corrected rows from clusters. "
                        + "Check the hg19 to hg38 chain and liftover log for missing or ambiguous codon positions.");
            int regions = (int) groups.values().stream().filter(g -> g.clustered > 0).count();
            return Map.of("corrected_rows", sites.size(), "gene_rows", n, "genes", groups.size(),
                    "region_genes", regions, "repeated_gene_rows", n - groups.size(), "cluster_rows", mapped,
                    "liftover_skipped", lost, "warnings", warnings);
        } catch (UncheckedIOException e) {
            throw e.getCause();
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid HotMAPS table. Check column names and values.", e);
        }
    }

    // A zero-record DataFrame constructed from [] has no columns. Pandas writes a single
    // blank line. Check gzip integrity even when there is no header for the TSV reader.
    private static boolean blankClusters(Path file) throws IOException {
        try (var raw = Files.newInputStream(file);
             var in = new BufferedReader(new InputStreamReader(new GZIPInputStream(raw), StandardCharsets.UTF_8))) {
            String first = in.readLine();
            if (first == null) throw invalid("Missing cluster header");
            if (!first.isEmpty()) return false;
            if (in.readLine() != null) throw invalid("Missing cluster header before data");
            return true;
        }
    }

    private static int compare(Path path, String cohort, Map<Key,Site> sites, Map<String,Gene> groups,
                               boolean cluster) throws IOException {
        var columns = new ArrayList<>(MTCO);
        if (cluster) columns.add("genomic position hg19");
        var seen = new HashSet<Key>();
        try (var table = IntogenTables.open(path, columns)) {
            schema(table, columns, path);
            for (var row : table) {
                checkRow(row, "Tumor Type", cohort);
                var key = new Key(row.get("HUGO Symbol"), row.get("Sequence Ontology Transcript"),
                        integer(row.get("CRAVAT Res"), "CRAVAT Res"));
                if (key.codon == 0 || key.codon < -1) throw invalid("Invalid reference codon for " + key);
                if (!seen.add(key)) throw invalid("Repeated residue " + key);
                var positions = positions(row.get("genomic position"));
                if (cluster) positions = positions(row.get("genomic position hg19"));
                var site = new Site(row.get("Ref AA"), row.get("chromosome"), positions, score(row));
                if (groups != null) {
                    sites.put(key, site);
                    Gene group = groups.computeIfAbsent(key.gene, k -> new Gene());
                    group.transcripts.merge(key.transcript, site.score, Score::min);
                    if (site.score.q <= .05) group.significant++;
                } else {
                    Site original = sites.get(key);
                    if (original == null || !original.aa.equals(site.aa)
                            || !original.chromosome.equals(site.chromosome) || !original.hg19.equals(site.hg19))
                        throw invalid("Residue metadata mismatch for " + key + " in " + path.getFileName());
                    site.score.compare(original.score, key.toString());
                }
            }
        }
        if (!cluster && seen.size() != sites.size()) throw invalid("Native and original corrected row counts differ");
        return seen.size();
    }

    private static int checkGenes(Path path, String cohort, Map<String,Gene> groups, List<String> warnings)
            throws IOException {
        int rows = 0, unassigned = 0;
        try (var raw = Files.newInputStream(path); var gzip = new GZIPInputStream(raw)) {
            if (gzip.read() == -1) throw invalid("Missing gene header");
        }
        try (var table = IntogenTables.open(path, GENES)) {
            schema(table, GENES, path);
            for (var row : table) {
                checkRow(row, "Cancer_Type", cohort);
                String name = row.get("GENE");
                Gene gene = groups.get(name);
                if (gene == null || gene.clustered > 0) throw invalid("Unexpected or repeated region gene " + name);
                int count = integer(row.get("TOTAL_HSP"), "TOTAL_HSP");
                int residues = integer(row.get("TOTAL_RES_HSP"), "TOTAL_RES_HSP");
                double median = IntogenTables.numeric(row.get("MEDIAN_RES_HSP"));
                if (count < 0 || residues < count || residues > gene.significant || !Double.isFinite(median))
                    throw invalid("Invalid region counts for " + name);
                if (count == 0) {
                    if (residues != 0 || median != 0) throw invalid("Nonzero summary for gene without regions " + name);
                    gene.unclustered.add(score(row));
                } else {
                    if (!gene.unclustered.isEmpty() || median < 1 || median > residues
                            || median * 2 != Math.rint(median * 2) || (count % 2 == 1 && median != Math.rint(median))
                            || (count <= 2 && median * count != residues))
                        throw invalid("Inconsistent region summary for " + name);
                    gene.clustered = residues;
                    score(row).compare(gene.transcripts.values().stream().reduce(Score::min).orElseThrow(), name);
                }
                rows++;
            }
        }
        // postprocess.py emits one row per transcript for genes lacking a region. Their
        // transcript IDs are absent from the output. Compare the complete multiset of minima.
        var order = Comparator.comparingDouble(Score::p).thenComparingDouble(Score::q);
        for (var entry : groups.entrySet()) {
            Gene gene = entry.getValue();
            unassigned += gene.significant - gene.clustered;
            if (gene.clustered > 0) continue;
            if (gene.unclustered.size() != gene.transcripts.size())
                throw invalid("Missing or extra transcript summaries for " + entry.getKey());
            var expected = gene.transcripts.values().stream().sorted(order).toList();
            gene.unclustered.sort(order);
            for (int i = 0; i < expected.size(); i++)
                expected.get(i).compare(gene.unclustered.get(i), entry.getKey());
        }
        if (rows > groups.size())
            warnings.add("HotMAPS retained " + (rows - groups.size()) + " repeated gene rows without regions. "
                    + "These transcript summaries lack transcript IDs. Check the corrected table before fitting.");
        if (unassigned > 0)
            warnings.add(unassigned + " significant HotMAPS residues have no region. Check structure coverage.");
        return rows;
    }

    private static void schema(CSVParser table, List<String> expected, Path path) throws IOException {
        if (table.getHeaderNames().size() != expected.size()) throw invalid("Unexpected columns in " + path.getFileName());
    }

    private static void checkRow(CSVRecord row, String column, String cohort) throws IOException {
        if (!row.isConsistent() || !cohort.equals(row.get(column)))
            throw invalid("Wrong cohort or ragged row " + row.getRecordNumber());
        for (String field : row) {
            if (field.isBlank() || !field.equals(field.strip()) || field.chars().anyMatch(Character::isISOControl))
                throw invalid("Missing or malformed field on row " + row.getRecordNumber());
        }
    }

    private static List<Integer> positions(String value) throws IOException {
        String[] fields = value.split(",", -1);
        if (fields.length != 3) throw invalid("Expected three genomic positions per codon");
        var coordinates = new ArrayList<Integer>(3);
        for (String field : fields) {
            int p = integer(field.strip(), "genomic position");
            if (p < 1) throw invalid("Expected one-based genomic positions");
            coordinates.add(p);
        }
        return coordinates;
    }

    private static int integer(String value, String field) throws IOException {
        try { return Integer.parseInt(value); }
        catch (NumberFormatException e) { throw invalid("Invalid " + field); }
    }

    private static Score score(CSVRecord row) throws IOException {
        double p = IntogenTables.numeric(row.get("Min p-value"));
        double q = IntogenTables.numeric(row.get("q-value"));
        // Tail summation in the original scorer may exceed one by a few ulps.
        if (!Double.isFinite(p) || !Double.isFinite(q) || p < 0 || q < 0 || p > 1 + 1e-12 || q > 1
                || (q < p && !close(p, q))) throw invalid("Invalid HotMAPS P or Q on row " + row.getRecordNumber());
        return new Score(p, q);
    }

    private static boolean close(double a, double b) {
        // Python 2's str(float) rounds to 12 significant decimal digits.
        return Math.abs(a - b) <= 6e-12 * Math.max(a, b);
    }

    private static IOException invalid(String reason) {
        return new IOException("HotMAPS results. " + reason);
    }
}
