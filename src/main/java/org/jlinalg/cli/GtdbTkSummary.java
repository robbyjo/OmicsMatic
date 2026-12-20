/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Summarizes the assignments in a GTDB release taxonomy or a GTDB-Tk classification report. */
final class GtdbTkSummary {
    static final String HELP = """
        gtdbtk summarize (--summary FILE[.gz] | --taxonomy FILE[.gz]) --out NEW
        Read a GTDB-Tk classification summary, or a headerless genome-ID/tab/GTDB-lineage table.
        Write per-genome assignments, named rank and lineage counts, and rank richness.
        Summary inputs also produce evidence.tsv with the original ANI, placement, method, notes and warnings.
        """;

    private static final List<String> RANKS = List.of("domain", "phylum", "class", "order", "family", "genus", "species");
    private static final String PREFIXES = "dpcofgs";
    private static final String RELATED = "other_related_references(genome_id,species_name,radius,ANI,AF)";
    private static final List<String> EVIDENCE = List.of("user_genome", "classification_method",
            "closest_genome_reference", "closest_genome_reference_radius", "closest_genome_taxonomy",
            "closest_genome_ani", "closest_genome_af", "closest_placement_reference", "closest_placement_radius",
            "closest_placement_taxonomy", "closest_placement_ani", "closest_placement_af", "placement_taxonomy",
            "note", RELATED, "msa_percent", "translation_table", "red_value", "warnings");

    private GtdbTkSummary() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("summary","taxonomy","out"));
            if (options.containsKey("summary") == options.containsKey("taxonomy"))
                throw new IOException("Supply exactly one of --summary and --taxonomy");
            boolean report = options.containsKey("summary");
            Path input = Path.of(FollowupSupport.required(options, report ? "summary" : "taxonomy"));
            return VariantScoreAnalysis.execute("gtdbtk", "summarize", options, out, err,
                    (dir, manifest, warnings) -> summarize(input, report, dir, manifest, warnings));
        } catch (Exception ex) { err.println("FAIL2. " + ex.getMessage()); return 2; }
    }

    private static String canonical(String column) {
        if (column.equals("pplacer_taxonomy")) return "placement_taxonomy";
        if (column.equals("aa_percent")) return "msa_percent";
        if (column.startsWith("fastani_")) return switch (column) {
            case "fastani_reference", "fastani_reference_radius", "fastani_taxonomy", "fastani_ani", "fastani_af" ->
                    "closest_genome_" + column.substring("fastani_".length());
            default -> column;
        };
        return column;
    }

    /** Maps the original writer's names into a stable evidence table, retaining extra input fields. */
    private record Layout(int width, int genome, int classification, List<String> evidence, int[] indices,
                          Map<String,String> originalNames) {
        static Layout report(String header) throws IOException {
            if (header == null) throw new IOException("Missing GTDB-Tk summary header");
            String[] columns = header.split("\t", -1);
            Map<String,Integer> positions = new HashMap<>();
            Map<String,String> names = new LinkedHashMap<>();
            List<String> output = new ArrayList<>(EVIDENCE);
            for (int i = 0; i < columns.length; i++) {
                String key = canonical(columns[i]);
                if (key.isBlank() || positions.putIfAbsent(key,i) != null)
                    throw new IOException("Empty or duplicated source field or alias: " + columns[i]);
                names.put(key, columns[i]);
                if (!key.equals("classification") && !EVIDENCE.contains(key)) output.add(key);
            }
            if (!positions.containsKey("classification"))
                throw new IOException("Expected a GTDB-Tk summary with user_genome and classification");
            for (String field : EVIDENCE) {
                // A published legacy 19-column example omits the closest-placement ANI radius.
                if (!positions.containsKey(field) && !field.equals("closest_placement_radius"))
                    throw new IOException("Missing GTDB-Tk classification-summary field: " + field);
            }
            int[] indices = output.stream().mapToInt(key -> positions.getOrDefault(key,-1)).toArray();
            return new Layout(columns.length, positions.get("user_genome"), positions.get("classification"),
                    List.copyOf(output), indices, names);
        }

        List<String> project(String[] fields) {
            List<String> row = new ArrayList<>(indices.length);
            for (int index : indices) row.add(index < 0 ? "" : fields[index]);
            return row;
        }
    }

    private record Lineage(String status, String deepest, List<String> names, List<String> paths) {
        static Lineage parse(String raw) throws IOException {
            List<String> names = new ArrayList<>(java.util.Collections.nCopies(RANKS.size(), ""));
            List<String> paths = new ArrayList<>(names);
            if (raw.isEmpty() || raw.equals("N/A")) return new Lineage("missing","",names,paths);
            if (Set.of("Unclassified", "Unclassified Bacteria", "Unclassified Archaea").contains(raw))
                return new Lineage("unclassified","",names,paths);
            String[] tokens = raw.split(";", -1);
            if (tokens.length != RANKS.size())
                throw new IOException("Expected seven ordered d__,p__,c__,o__,f__,g__,s__ fields or a GTDB-Tk Unclassified label");
            String deepest = "";
            StringBuilder prefix = new StringBuilder();
            for (int i = 0; i < tokens.length; i++) {
                String token = tokens[i];
                if (!token.startsWith(PREFIXES.charAt(i) + "__"))
                    throw new IOException("Invalid or out-of-order " + RANKS.get(i) + " field: " + token);
                if (i > 0) prefix.append(';');
                prefix.append(token);
                if (token.length() > 3) {
                    names.set(i,token.substring(3));
                    paths.set(i,prefix.toString());
                    deepest = RANKS.get(i);
                }
            }
            return new Lineage(deepest.isEmpty() ? "no_named_ranks" : "assigned", deepest, names, paths);
        }
    }

    @FunctionalInterface
    private interface Visit {
        void row(Layout layout, String[] fields, String id, String raw, Lineage lineage) throws IOException;
    }

    private static Set<String> read(java.io.BufferedReader reader, Layout layout, Visit visit) throws IOException {
        var ids = new HashSet<String>();
        int number = layout == null ? 0 : 1;
        int width = layout == null ? 2 : layout.width();
        for (String line; (line = reader.readLine()) != null;) {
            number++;
            if (line.isEmpty()) continue;
            String[] fields = line.split("\t", -1);
            if (fields.length != width) throw new IOException("Line " + number + ": expected " + width + " tab-separated fields, found " + fields.length);
            String id = fields[layout == null ? 0 : layout.genome()];
            String raw = fields[layout == null ? 1 : layout.classification()];
            if (id.isBlank() || !ids.add(id)) throw new IOException("Line " + number + ": empty or duplicate genome ID '" + id + "'");
            try {
                Lineage lineage = Lineage.parse(raw);
                if (visit != null) visit.row(layout, fields, id, raw, lineage);
            } catch (IOException ex) { throw new IOException("Line " + number + " (" + id + "): " + ex.getMessage(),ex); }
        }
        return ids;
    }

    static Set<String> validateSummary(Path path) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            return read(reader, Layout.report(reader.readLine()), null);
        }
    }

    private static final class Census {
        private final List<Set<String>> labels = new ArrayList<>();
        private final List<Map<String,Long>> paths = new ArrayList<>();
        private final long[] assigned = new long[RANKS.size()];
        private final Map<String,Map<String,Long>> counts = new LinkedHashMap<>();
        private long warnings;

        Census() {
            for (int i = 0; i < RANKS.size(); i++) {
                labels.add(new HashSet<>());
                paths.add(new TreeMap<>());
            }
        }

        void count(String dimension, String value) {
            counts.computeIfAbsent(dimension, unused -> new TreeMap<>()).merge(value,1L,Long::sum);
        }

        void accept(Lineage lineage) {
            count("total","all");
            count("status",lineage.status());
            count("deepest_rank",lineage.deepest());
            for (int i = 0; i < RANKS.size(); i++) {
                if (lineage.names().get(i).isEmpty()) continue;
                assigned[i]++;
                labels.get(i).add(lineage.names().get(i));
                paths.get(i).merge(lineage.paths().get(i),1L,Long::sum);
            }
        }

        void write(Path dir, int n) throws IOException {
            try (var ranks = Files.newBufferedWriter(dir.resolve("ranks.tsv"));
                 var lineages = Files.newBufferedWriter(dir.resolve("lineages.tsv"));
                 var tallies = Files.newBufferedWriter(dir.resolve("counts.tsv"))) {
                ranks.write("rank\tassigned_genomes\tunassigned_genomes\tdistinct_taxon_labels\tdistinct_lineages\n");
                lineages.write("rank\tlineage\tgenomes\n");
                tallies.write("dimension\tvalue\tgenomes\n");
                for (int i = 0; i < RANKS.size(); i++) {
                    String rank = RANKS.get(i);
                    ranks.write(rank + "\t" + assigned[i] + "\t" + (n-assigned[i]) + "\t" + labels.get(i).size() + "\t" + paths.get(i).size() + "\n");
                    for (var entry : paths.get(i).entrySet())
                        lineages.write(rank + "\t" + entry.getKey() + "\t" + entry.getValue() + "\n");
                }
                for (var dim : counts.entrySet())
                    for (var entry : dim.getValue().entrySet())
                        tallies.write(dim.getKey() + "\t" + entry.getKey() + "\t" + entry.getValue() + "\n");
            }
        }
    }

    private static void summarize(Path input, boolean report, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        Census census = new Census();
        Set<String> ids;
        try (var reader = FollowupSupport.textReader(input);
             var assignments = Files.newBufferedWriter(dir.resolve("classifications.tsv"));
             BufferedWriter evidence = report ? Files.newBufferedWriter(dir.resolve("evidence.tsv")) : null) {
            Layout layout = report ? Layout.report(reader.readLine()) : null;
            assignments.write("user_genome\tclassification\tstatus\tdeepest_rank\t" + String.join("\t",RANKS) + "\n");
            if (report) {
                evidence.write(String.join("\t",layout.evidence()) + "\n");
                manifest.put("evidence_source_columns",layout.originalNames());
            }
            ids = read(reader,layout,(schema,fields,id,raw,lineage) -> {
                assignments.write(id + "\t" + raw + "\t" + lineage.status() + "\t" + lineage.deepest() + "\t" + String.join("\t",lineage.names()) + "\n");
                census.accept(lineage);
                if (schema != null) {
                    List<String> row = schema.project(fields);
                    evidence.write(String.join("\t",row) + "\n");
                    census.count("classification_method",row.get(EVIDENCE.indexOf("classification_method")));
                    String sourceWarning = row.get(EVIDENCE.indexOf("warnings"));
                    if (!sourceWarning.isEmpty() && !sourceWarning.equals("N/A")) census.warnings++;
                }
            });
        }
        if (ids.isEmpty()) throw new VariantScoreAnalysis.Unavailable("The input contains no genome assignments");
        census.write(dir,ids.size());
        if (census.warnings > 0) warnings.add(census.warnings + " genome rows contain original GTDB-Tk warnings. Review evidence.tsv.");
        long unresolved = ids.size() - census.counts.get("status").getOrDefault("assigned",0L);
        if (unresolved > 0) warnings.add(unresolved + " genome rows have no named rank. See their original classification in classifications.tsv.");
        if (!report) warnings.add("The two-column taxonomy file supplies genome IDs and lineage strings only. For ANI, placement, notes and warnings supply the original --summary.");
        manifest.put("source_format", report ? "gtdbtk-summary" : "gtdb-taxonomy");
        manifest.put("input_sha256",FollowupSupport.hash(input));
        manifest.put("genomes",ids.size());
        manifest.put("source_warning_rows",census.warnings);
    }
}
