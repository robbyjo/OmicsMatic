/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.*;

/** Read project CELLEX tables and prepare an audited, one-to-one gene axis for CELLECT. */
final class CellectGeneMap {
    private CellectGeneMap() {}
    private static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setRecordSeparator("\n").get();
    private static final CSVFormat CSV = CSVFormat.DEFAULT.builder().setRecordSeparator("\n").get();

    static BufferedReader open(Path path) throws IOException {
        BufferedInputStream input = new BufferedInputStream(Files.newInputStream(path));
        try {
            input.mark(2);
            boolean gzip = input.read() == 0x1f && input.read() == 0x8b;
            input.reset();
            return new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(input) : input, StandardCharsets.UTF_8));
        } catch (IOException e) {
            input.close();
            throw e;
        }
    }

    /** CELLEX writes gene_id TSV; upstream CELLECT reads the gene column from CSV. */
    static Path sourceCsv(Path input, Path work) throws IOException {
        String first;
        try (var r = open(input)) { first = r.readLine(); }
        if (first == null) throw new IOException("Empty gene specificity matrix.");
        boolean tsv = first.startsWith("gene_id\t") || first.startsWith("gene\t")
                || first.startsWith("\"gene_id\"\t") || first.startsWith("\"gene\"\t");
        if (!tsv) return input;
        Path canonical = work.resolve("specificity.csv");
        try (var r = open(input); var records = TSV.parse(r); var writer = Files.newBufferedWriter(canonical)) {
            Iterator<CSVRecord> rows = records.iterator();
            var header = rows.next().toList();
            List<String> labels = new ArrayList<>(header);
            labels.set(0, "gene");
            writeCsv(writer, labels);
            while (rows.hasNext()) {
                CSVRecord row = rows.next();
                if (row.size() != labels.size()) throw new IOException("Wrong number of specificity values on TSV record " + row.getRecordNumber());
                writeCsv(writer, row);
            }
        }
        return canonical;
    }

    private static void writeCsv(Writer writer, Iterable<String> fields) throws IOException {
        boolean first = true;
        for (String value : fields) {
            if (!first) writer.write(',');
            first = false;
            if (value.indexOf(',') >= 0 || value.indexOf('"') >= 0 || value.indexOf('\n') >= 0 || value.indexOf('\r') >= 0)
                writer.write("\"" + value.replace("\"", "\"\"") + "\"");
            else writer.write(value);
        }
        writer.write('\n');
    }

    private record Reference(Set<String> coordinates, Map<String,Set<String>> oldNames, Map<String,Set<String>> coordinateNames) {}
    private record Decision(String target, String reason, boolean accepted) {}

    private static Reference reference(Path genes, Path names) throws IOException {
        Set<String> known = new HashSet<>();
        Map<String,Set<String>> coordinateNames = new HashMap<>(), oldNames = new HashMap<>();
        try (var r = open(genes)) {
            for (String line; (line = r.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("\\s+");
                if (f.length != 6 || !f[1].matches("(?:[1-9]|1[0-9]|2[0-2])") || !known.add(f[0]))
                    throw new IOException("Use the CELLECT release's unique autosomal GRCh37 gene coordinates, including gene names.");
                coordinateNames.computeIfAbsent(f[5], k -> new HashSet<>()).add(f[0]);
            }
        }
        try (var r = open(names); var records = TSV.builder().setHeader().setSkipHeaderRecord(true).get().parse(r)) {
            if (!records.getHeaderNames().containsAll(List.of("ensembl_gene_id", "gene_name_optimal", "gene_name_version")))
                throw new IOException("The Ensembl name map needs ensembl_gene_id, gene_name_optimal and gene_name_version.");
            for (CSVRecord row : records) {
                if (!row.isConsistent() || row.get("ensembl_gene_id").isBlank())
                    throw new IOException("Malformed gene-name map row " + row.getRecordNumber());
                for (String field : List.of("gene_name_optimal", "gene_name_version")) {
                    String name = row.get(field);
                    if (!name.isEmpty()) oldNames.computeIfAbsent(name, k -> new HashSet<>()).add(row.get("ensembl_gene_id"));
                }
            }
        }
        if (known.isEmpty() || oldNames.isEmpty()) throw new IOException("The coordinate or gene-name reference is empty.");
        return new Reference(known, oldNames, coordinateNames);
    }

    private static Map<String,String> featureNames(Path features) throws IOException {
        Map<String,String> names = new HashMap<>();
        if (features != null) try (var r = open(features); var records = TSV.parse(r)) {
            for (CSVRecord row : records) {
                String symbol = row.size() == 1 ? row.get(0) : row.get(1);
                if (row.get(0).isEmpty() || symbol.isEmpty() || names.putIfAbsent(row.get(0), symbol) != null)
                    throw new IOException("Each --features row needs a unique ID. Supply the symbol alone or the ID and symbol in the first two columns.");
            }
        }
        return names;
    }

    private static Decision resolve(String id, String symbol, Reference ref) {
        if (ref.coordinates().contains(id)) return new Decision(id, "geo_ensembl_id", true);
        Set<String> old = ref.oldNames().getOrDefault(symbol, Set.of());
        Set<String> current = ref.coordinateNames().getOrDefault(symbol, Set.of());
        Set<String> candidates = new HashSet<>(old);
        candidates.addAll(current);
        if (candidates.isEmpty()) return new Decision("", "no_exact_v90_or_v91_label", false);
        if (candidates.size() != 1) return new Decision("", "ambiguous_exact_labels", false);
        String target = candidates.iterator().next();
        if (!ref.coordinates().contains(target)) return new Decision(target, "v90_exact_outside_v91_coordinate_set", false);
        return new Decision(target, old.isEmpty() ? "v91_exact_only" : current.isEmpty() ? "v90_exact_only" : "both_exact", true);
    }

    static void run(Path specificity, Path coordinates, Path nameMap, Path features, Path results) throws IOException {
        Reference ref = reference(coordinates, nameMap);
        Map<String,String> names = featureNames(features);
        Map<String,Decision> decisions = new LinkedHashMap<>();
        Map<String,Integer> targets = new HashMap<>();
        List<String> header;
        int geneColumn;
        try (var r = open(specificity); var records = CSV.parse(r)) {
            Iterator<CSVRecord> rows = records.iterator();
            if (!rows.hasNext()) throw new IOException("Empty specificity matrix.");
            header = rows.next().toList();
            geneColumn = header.indexOf("gene");
            if (header.size() < 2 || geneColumn < 0 || new HashSet<>(header).size() != header.size()
                    || header.stream().anyMatch(String::isBlank))
                throw new IOException("Use a unique gene column and at least one named cell type.");
            while (rows.hasNext()) {
                CSVRecord row = rows.next();
                if (row.size() != header.size() || row.get(geneColumn).isEmpty()) throw new IOException("Invalid specificity record " + row.getRecordNumber());
                String id = row.get(geneColumn);
                String symbol = features == null ? id : names.get(id);
                if (symbol == null) throw new IOException("No --features mapping for input row " + id);
                Decision decision = resolve(id, symbol, ref);
                if (decisions.putIfAbsent(id, decision) != null) throw new IOException("Duplicate source gene ID " + id);
                if (decision.accepted()) targets.merge(decision.target(), 1, Integer::sum);
            }
        }
        Files.createDirectories(results);
        Map<String,Integer> counts = new TreeMap<>();
        int included = 0;
        try (var r = open(specificity); var records = CSV.parse(r);
             var matrix = Files.newBufferedWriter(results.resolve("specificity.csv"));
             var audit = Files.newBufferedWriter(results.resolve("crosswalk.tsv"))) {
            Iterator<CSVRecord> rows = records.iterator();
            rows.next();
            List<String> outputColumns = new ArrayList<>(header);
            outputColumns.remove(geneColumn);
            outputColumns.add(0, "gene");
            writeCsv(matrix, outputColumns);
            FollowupSupport.row(audit, new String[]{"source_feature", "source_symbol", "matched_ensembl_id", "decision", "included"});
            while (rows.hasNext()) {
                CSVRecord row = rows.next();
                String id = row.get(geneColumn);
                Decision d = decisions.get(id);
                boolean unique = d.accepted() && targets.get(d.target()) == 1;
                String reason = d.accepted() && !unique ? "multiple_source_labels_for_one_id" : d.reason();
                counts.merge(reason, 1, Integer::sum);
                FollowupSupport.row(audit, new String[]{id, names.getOrDefault(id, id), d.target(), reason, unique ? "1" : "0"});
                if (unique) {
                    List<String> values = new ArrayList<>(row.toList());
                    values.remove(geneColumn);
                    values.add(0, d.target());
                    writeCsv(matrix, values);
                    included++;
                }
            }
        }
        int dropped = decisions.size() - included;
        List<String> warnings = new ArrayList<>();
        if (dropped > 0) warnings.add("Excluded " + dropped + " of " + decisions.size() + " input genes. Review crosswalk.tsv for unmatched, ambiguous or shared IDs.");
        if (included == 0) warnings.add("No input genes map one-to-one to the autosomal reference. Check the gene IDs, symbols and release before scoring.");
        Map<String,Object> report = new LinkedHashMap<>();
        report.put("operation", "map-genes");
        report.put("version", CellectCli.VERSION);
        report.put("backend", "native");
        report.put("status", included == 0 ? "unreportable" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
        report.put("specificity_rows", decisions.size());
        report.put("included", included);
        report.put("excluded", dropped);
        report.put("policy_counts", counts);
        report.put("warnings", warnings);
        Files.writeString(results.resolve("run.json"), RegenieRuntime.json(report) + "\n");
    }
}
