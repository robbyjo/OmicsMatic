/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.genetics.GenomicIntervals;

final class MendelVarOverlap {
    private MendelVarOverlap() {}

    private static final CSVFormat TSV = CSVFormat.RFC4180.builder().setDelimiter('\t').setRecordSeparator('\n').get();
    private static final List<String> LOCUS = List.of("ID", "chrom", "interval_start", "interval_end");
    private static final List<String> GENE = List.of("gene_name", "alias_symbol", "hgnc_id", "Ensembl_gene_id", "gene_start", "gene_end", "strand");
    private static final List<String> META = List.of("genome_build", "annotation_version");
    private static final List<String> COLUMNS = java.util.stream.Stream.concat(LOCUS.stream(), GENE.stream()).toList();

    private record Bounds(int chromosome, long start, long end) {
        private static final Comparator<Bounds> ORDER = Comparator.comparingInt(Bounds::chromosome)
                .thenComparingLong(Bounds::start).thenComparingLong(Bounds::end);
        String label() { return "chr" + (chromosome == 23 ? "X" : chromosome == 24 ? "Y" : Integer.toString(chromosome)); }
        GenomicIntervals.Interval index(String id) {
            return new GenomicIntervals.Interval(label(), start - 1, end, id, ".");
        }
    }

    private record Gene(Bounds region, String strand, String name, String hgnc, String ensembl) {
        GenomicIntervals.Interval flanked(int upstream, int downstream) {
            long left = Math.max(1, region.start - (strand.equals("-") ? downstream : upstream));
            long right = Math.addExact(region.end, strand.equals("-") ? upstream : downstream);
            return new Bounds(region.chromosome, left, right).index(hgnc);
        }
    }
    private record Association(String alias, List<String> evidence) {}
    private record Annotation(Gene gene, List<Association> associations) {}

    private static Bounds bounds(CSVRecord row, String startField, String endField) throws IOException {
        String chromosome = row.get("chrom");
        String name = chromosome.startsWith("chr") ? chromosome.substring(3) : chromosome;
        int rank;
        if (name.equals("X")) rank = 23;
        else if (name.equals("Y")) rank = 24;
        else {
            try { rank = Integer.parseInt(name); }
            catch (NumberFormatException ex) { throw invalid(row, "Invalid human chromosome " + chromosome); }
            if (rank < 1 || rank > 22 || !Integer.toString(rank).equals(name))
                throw invalid(row, "Expected autosome 1–22, X or Y, got " + chromosome);
        }
        long start, end;
        try {
            start = Long.parseLong(row.get(startField));
            end = Long.parseLong(row.get(endField));
        } catch (NumberFormatException ex) { throw invalid(row, "Expected integer coordinates for " + startField + ", " + endField); }
        if (start < 1 || end < start) throw invalid(row, "Expected positive inclusive coordinates with start <= end");
        return new Bounds(rank, start, end);
    }

    private static IOException invalid(CSVRecord row, String message) {
        return new IOException(message + " at data record " + row.getRecordNumber());
    }

    private static CSVParser open(Path path) throws IOException {
        var reader = FollowupSupport.textReader(path);
        try {
            return TSV.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader);
        } catch (IOException | RuntimeException ex) {
            reader.close();
            throw ex;
        }
    }

    private static void checkHeader(CSVParser table, List<String> required) throws IOException {
        List<String> header = table.getHeaderNames();
        if (new HashSet<>(header).size() != header.size() || header.stream().anyMatch(String::isBlank))
            throw new IOException("Duplicate or blank column in the input");
        for (String field : required) if (!header.contains(field)) throw new IOException("Missing column " + field);
    }

    private static void checkRow(CSVRecord row, String build, String release) throws IOException {
        if (!row.isConsistent()) throw invalid(row, "Unexpected number of columns");
        if (row.isMapped("genome_build") && !build.equals(row.get("genome_build")))
            throw invalid(row, "genome_build does not match the declared " + build);
        if (row.isMapped("annotation_version") && !release.equals(row.get("annotation_version")))
            throw invalid(row, "annotation_version does not match the declared " + release);
    }

    private static String text(CSVRecord row, String field) throws IOException {
        String value = row.get(field);
        if (value.isBlank()) throw invalid(row, "Missing " + field);
        return value;
    }

    static void overlap(Path loci, Path annotation, String build, String release, int upstream, int downstream,
                        Path work, Map<String,Object> manifest) throws IOException {
        var queries = new java.util.TreeMap<Bounds,List<String>>(Bounds.ORDER);
        long locusCount = 0;
        try (var table = open(loci)) {
            checkHeader(table, LOCUS);
            checkHeader(table, List.of("genome_build"));
            for (var row : table) {
                checkRow(row, build, release);
                Bounds range = bounds(row, "interval_start", "interval_end");
                queries.computeIfAbsent(range, key -> new ArrayList<>()).add(text(row, "ID"));
                locusCount++;
            }
        }
        if (queries.isEmpty()) throw new IOException("No input intervals");
        Map<String,Annotation> genes = new LinkedHashMap<>();
        List<String> evidence;
        long ignored = 0;
        try (var table = open(annotation)) {
            checkHeader(table, GENE);
            checkHeader(table, META);
            checkHeader(table, List.of("chrom"));
            evidence = new ArrayList<>(table.getHeaderNames());
            evidence.removeAll(GENE);
            evidence.removeAll(META);
            evidence.remove("chrom");
            if (evidence.isEmpty() || evidence.stream().anyMatch(LOCUS::contains))
                throw new IOException("Supply disease-evidence columns distinct from the locus columns");
            for (var row : table) {
                checkRow(row, build, release);
                String hgnc = text(row, "hgnc_id");
                if (hgnc.equals("NA")) { ignored++; continue; }
                String strand = row.get("strand");
                if (!Set.of("+", "-").contains(strand)) throw invalid(row, "Expected gene strand + or -");
                Gene gene = new Gene(bounds(row, "gene_start", "gene_end"), strand, text(row, "gene_name"),
                        hgnc, text(row, "Ensembl_gene_id"));
                Annotation entry = genes.computeIfAbsent(hgnc, key -> new Annotation(gene, new ArrayList<>()));
                if (!entry.gene.equals(gene)) throw invalid(row, "Conflicting canonical gene records for HGNC " + hgnc);
                String alias = row.get("alias_symbol");
                entry.associations.add(new Association(alias.isBlank() ? "NA" : alias, evidence.stream().map(row::get).toList()));
            }
        }
        manifest.put("intervals", locusCount);
        manifest.put("canonical_genes", genes.size());
        manifest.put("annotation_rows_without_hgnc", ignored);
        var index = new GenomicIntervals.Index(genes.values().stream().map(g -> g.gene.flanked(upstream, downstream)).toList());
        long written = 0, matched = 0;
        try (var writer = new VariantScoreAnalysis.TableWriter(Files.newBufferedWriter(work.resolve("disease_overlap.txt")))) {
            List<String> header = new ArrayList<>(COLUMNS);
            header.addAll(evidence);
            writer.printRecord(header.toArray());
            for (var q : queries.entrySet()) {
                var hits = index.overlaps(q.getKey().index("query"), false).stream().map(hit -> genes.get(hit.id()))
                        .sorted(Comparator.comparing(entry -> entry.gene.region, Bounds.ORDER)).toList();
                if (!hits.isEmpty()) matched += q.getValue().size();
                // Upstream sorts on coordinates only. Within equal coordinate tuples preserve input and evidence multiplicity.
                for (int start = 0; start < hits.size();) {
                    int end = start + 1;
                    while (end < hits.size() && hits.get(start).gene.region.equals(hits.get(end).gene.region)) end++;
                    for (String id : q.getValue()) for (Annotation hit : hits.subList(start, end)) {
                        Gene g = hit.gene;
                        for (Association a : hit.associations) {
                            var values = new ArrayList<Object>(List.of(id, q.getKey().label(), q.getKey().start, q.getKey().end,
                                    g.name, a.alias, g.hgnc, g.ensembl, g.region.start, g.region.end, g.strand));
                            values.addAll(a.evidence);
                            writer.printRecord(values.toArray());
                            written++;
                        }
                    }
                    start = end;
                }
            }
        }
        manifest.put("matched_intervals", matched);
        manifest.put("unmatched_intervals", locusCount - matched);
        manifest.put("disease_overlap_rows", written);
        if (written == 0) throw new IOException("No overlapping genes with supplied Mendelian disease evidence. Check build, intervals and annotation coverage");
    }

    static void review(Path input, Path termPath, String fieldList, String build, String release,
                       Map<String,MendelVarOntology> ontologies, Path work,
                       Map<String,Object> manifest, List<String> warnings) throws IOException {
        List<String> fields = Arrays.stream(fieldList.split(",", -1)).map(String::strip).toList();
        if (fields.stream().anyMatch(String::isEmpty) || new HashSet<>(fields).size() != fields.size())
            throw new IOException("Select unique nonempty field names");
        if (!fields.containsAll(ontologies.keySet()))
            throw new IOException("Include each supplied ontology field in --fields: " + ontologies.keySet());
        var terms = new LinkedHashMap<String,String>();
        try (var reader = FollowupSupport.textReader(termPath)) {
            for (String line; (line = reader.readLine()) != null;) {
                String term = line.strip();
                if (!term.isEmpty()) terms.putIfAbsent(term.toLowerCase(Locale.ROOT), term);
            }
        }
        if (terms.isEmpty()) throw new IOException("Supply at least one literal keyword");
        long total = 0, selected = 0, hits = 0;
        long unresolved = 0, mapped = 0, ontologyHits = 0;
        try (var table = open(input);
             var rows = new VariantScoreAnalysis.TableWriter(Files.newBufferedWriter(work.resolve("selected.tsv")));
             var matches = new VariantScoreAnalysis.TableWriter(Files.newBufferedWriter(work.resolve("keyword-matches.tsv")));
             var definitions = ontologies.isEmpty() ? null : new VariantScoreAnalysis.TableWriter(Files.newBufferedWriter(work.resolve("ontology-matches.tsv")));
             var missing = ontologies.isEmpty() ? null : new VariantScoreAnalysis.TableWriter(Files.newBufferedWriter(work.resolve("ontology-unmapped.tsv")))) {
            checkHeader(table, COLUMNS);
            checkHeader(table, fields);
            rows.printRecord(table.getHeaderNames().toArray());
            matches.printRecord("source_record", "ID", "gene_name", "field", "keyword");
            if (definitions != null) {
                definitions.printRecord("source_record", "ID", "gene_name", "field", "input_id", "canonical_id", "identifier_type",
                        "obsolete", "matched_property", "keyword", "matched_text", "ontology_release");
                missing.printRecord("source_record", "ID", "gene_name", "field", "input_id", "ontology_release", "reason");
            }
            for (var record : table) {
                checkRow(record, build, release);
                bounds(record, "interval_start", "interval_end");
                bounds(record, "gene_start", "gene_end");
                String id = text(record, "ID"), gene = text(record, "gene_name");
                total++;
                boolean keep = false;
                for (String field : fields) {
                    String value = record.get(field);
                    if (value.isBlank() || value.equals("NA") || value.equals(".")) continue;
                    String lower = value.toLowerCase(Locale.ROOT);
                    for (var entry : terms.entrySet()) if (lower.contains(entry.getKey())) {
                        matches.printRecord(total, id, gene, field, entry.getValue());
                        keep = true;
                        hits++;
                    }
                    MendelVarOntology ontology = ontologies.get(field);
                    if (ontology == null) continue;
                    for (String token : MendelVarOntology.tokens(value)) {
                        var term = ontology.lookup(token);
                        if (term == null) {
                            missing.printRecord(total, id, gene, field, token, ontology.release(), ontology.unresolvedReason(token));
                            unresolved++;
                            continue;
                        }
                        mapped++;
                        long found = ontologyHits(definitions, total, id, gene, field, token, term, ontology, terms);
                        ontologyHits += found;
                        if (found > 0) keep = true;
                    }
                }
                if (keep) { rows.printRecord(record.toList().toArray()); selected++; }
            }
        }
        manifest.put("selection_fields", fields);
        manifest.put("literal_keywords", List.copyOf(terms.values()));
        manifest.put("reviewed_rows", total);
        manifest.put("selected_rows", selected);
        manifest.put("keyword_field_matches", hits);
        if (!ontologies.isEmpty()) {
            manifest.put("resolved_ontology_record_field_ids", mapped);
            manifest.put("unresolved_ontology_record_field_ids", unresolved);
            manifest.put("ontology_property_keyword_matches", ontologyHits);
            if (unresolved > 0) warnings.add(unresolved + " identifiers across source records could not be resolved. "
                    + "Review ontology-unmapped.tsv, verify identifier namespaces and the supplied releases, then rerun as needed.");
        }
        if (selected == 0) warnings.add("No records matched the selected terms and fields. Verify the vocabulary and field selection.");
    }
    private static long ontologyHits(VariantScoreAnalysis.TableWriter out, long row, String id, String gene, String field, String token,
                                     MendelVarOntology.Term term, MendelVarOntology ontology,
                                     Map<String,String> keywords) throws IOException {
        long hits = 0;
        String kind = term.id().equals(ontology.qualified(token)) ? "primary" : "alternate";
        for (String property : List.of("name", "definition")) {
            String text = property.equals("name") ? term.name() : term.definition();
            String lower = text.toLowerCase(Locale.ROOT);
            for (var keyword : keywords.entrySet()) if (lower.contains(keyword.getKey())) {
                out.printRecord(row, id, gene, field, token, term.id(), kind, term.obsolete(), property,
                        keyword.getValue(), text, ontology.release());
                hits++;
            }
        }
        return hits;
    }

}
