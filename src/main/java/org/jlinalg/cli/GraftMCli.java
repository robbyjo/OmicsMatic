/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringJoiner;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.GraftMClassification.Hit;

/** Confidence assignment from prepared placements, plus P054 marker abundance reporting. */
final class GraftMCli {
    private GraftMCli() {}

    static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    private static final String HELP = """
            graftm classify --taxonomy TAXONOMY.csv --placements CLASSIFIED.json --out NEW
              [--samples INDEX.tsv] [--cutoff 0.75] [--mode cutoff|resolve]
            GraftM 0.14 forward placement assignments and lineage counts in Java.
            Supply classified placements with classification first and a like_weight_ratio field.
            Each nm name ends in _INDEX. Optional index/sample TSV sets names and sample order.
            No raw read processing, search, alignment, tree inference or paired-read reconciliation.

            graftm abundance --counts TABLE.tsv --marker bac_amoA|arch_amoA|pNXR|cNXR
              --depth DEPTH.tsv [--pairs PAIRS.tsv] [--absent error|zero] --out NEW
            P054 per-lineage RPKM from prepared counts. DEPTH needs sample and after_total_reads.
            PAIRS (bac_amoA only) needs first, second and sample. Supply --absent zero only
            to reproduce the study's zero fill. Review samples.tsv and unmatched.tsv.
            Read WARNINGS.md and analysis-status.json. SKIP3 means restore the missing file.
            FAIL2 means check formats, IDs and parameters and retry in a new output directory.
            See docs/literature/graftm.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help") || args[0].equals("help") || args[0].equals("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            Set<String> flags = switch (op) {
                case "classify" -> Set.of("taxonomy", "placements", "samples", "cutoff", "mode", "out");
                case "abundance" -> Set.of("counts", "marker", "depth", "pairs", "absent", "out");
                default -> throw new IllegalArgumentException("Use classify or abundance");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), flags);
            return VariantScoreAnalysis.execute("graftm", op, opts, out, err, (dir, manifest, warnings) -> {
                if (op.equals("abundance")) GraftMAbundance.run(opts, dir, manifest, warnings);
                else classify(opts, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See graftm --help.");
            return 2;
        }
    }

    static String name(String value) {
        if (value.indexOf('"') >= 0 || value.isBlank() || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IllegalArgumentException("Supply nonempty identifiers without quotes, padding or control characters");
        return value;
    }

    static Pin input(Map<String,String> opts, String key, Map<String,Object> manifest) throws IOException {
        var pin = AnalysisFileSupport.input(opts, key);
        manifest.put(key + "_sha256", pin.sha256());
        return pin;
    }

    private static Map<String,List<String>> taxonomy(Pin file) throws IOException {
        Map<String,List<String>> taxa = new LinkedHashMap<>();
        try (var csv = AnalysisFileSupport.open(file.path(), CSVFormat.DEFAULT, "tax_id", "root")) {
            var header = csv.getHeaderNames();
            if (header.size() < 5 || !header.subList(0, 5).equals(List.of("tax_id", "parent_id", "rank", "tax_name", "root")))
                throw new IOException("Expected the GraftM taxonomy CSV header and rank columns");
            for (var row : csv) {
                String id = name(AnalysisFileSupport.field(row, "tax_id"));
                if (!row.get(4).equals("Root")) throw new IOException("Expected Root for " + id);
                var lineage = new ArrayList<>(List.of("Root"));
                for (int i = 5; i < row.size(); i++) {
                    if (row.get(i).isEmpty()) continue;
                    if (row.get(i).contains(";") || row.get(i).contains(","))
                        throw new IOException("Unexpected delimiter in rank for " + id);
                    lineage.add(name(row.get(i)));
                }
                if (taxa.putIfAbsent(id, List.copyOf(lineage)) != null)
                    throw new IOException("Duplicate taxonomy ID " + id);
            }
        }
        file.check();
        if (taxa.isEmpty()) throw new IOException("Provide taxonomy rows");
        return taxa;
    }

    private static JsonReader reader(Pin p) throws IOException {
        var in = new JsonReader(FollowupSupport.textReader(p.path()));
        in.setStrictness(Strictness.STRICT);
        return in;
    }

    private static String string(JsonReader in) throws IOException {
        if (in.peek() != JsonToken.STRING) throw new IOException("Expected a string at " + in.getPath());
        return name(in.nextString());
    }

    private static double number(JsonReader in) throws IOException {
        if (in.peek() != JsonToken.NUMBER) throw new IOException("Expected a number at " + in.getPath());
        double v = in.nextDouble();
        if (!Double.isFinite(v) || v < 0) throw new IOException("Invalid weight at " + in.getPath());
        return v;
    }

    // The fields key can follow placements. Stream twice without retaining the whole JSON tree.
    private static List<String> fields(Pin json) throws IOException {
        List<String> fields = new ArrayList<>();
        var keys = new HashSet<String>();
        try (var in = reader(json)) {
            in.beginObject();
            while (in.hasNext()) {
                String key = in.nextName();
                if (!keys.add(key)) throw new IOException("Repeated JSON key " + key);
                if (!key.equals("fields")) {
                    in.skipValue();
                    continue;
                }
                in.beginArray();
                while (in.hasNext()) fields.add(string(in));
                in.endArray();
            }
            in.endObject();
            if (in.peek() != JsonToken.END_DOCUMENT) throw new IOException("Trailing placement data");
        }
        json.check();
        if (!keys.contains("placements") || fields.isEmpty() || !fields.get(0).equals("classification")
                || !fields.contains("like_weight_ratio") || new HashSet<>(fields).size() != fields.size())
            throw new IOException("Supply classified placements with unique fields, classification first and like_weight_ratio");
        return fields;
    }

    private record Group(List<Hit> hits, List<String> names, int nonUnit) {}

    private static Group group(JsonReader in, List<String> fields) throws IOException {
        var hits = new ArrayList<Hit>();
        var names = new ArrayList<String>();
        int nonUnit = 0;
        int pos = fields.indexOf("like_weight_ratio");
        var keys = new HashSet<String>();
        in.beginObject();
        while (in.hasNext()) {
            String key = in.nextName();
            if (!keys.add(key)) throw new IOException("Repeated group key " + key);
            switch (key) {
                case "p" -> {
                    in.beginArray();
                    while (in.hasNext()) {
                        in.beginArray();
                        String id = null;
                        if (in.peek() == JsonToken.NULL) in.nextNull();
                        else id = string(in);
                        double weight = 0;
                        for (int i = 1; i < fields.size(); i++) {
                            if (i == pos) weight = number(in);
                            else in.skipValue();
                        }
                        in.endArray();
                        hits.add(new Hit(id, weight));
                    }
                    in.endArray();
                }
                case "nm" -> {
                    in.beginArray();
                    while (in.hasNext()) {
                        in.beginArray();
                        names.add(string(in));
                        double mass = number(in);
                        if (mass <= 0) throw new IOException("Expected a positive nm multiplicity");
                        if (mass != 1) nonUnit++;
                        in.endArray();
                    }
                    in.endArray();
                }
                default -> in.skipValue();
            }
        }
        in.endObject();
        if (names.isEmpty() || hits.isEmpty()) throw new IOException("Each group needs p and nm entries");
        return new Group(hits, names, nonUnit);
    }

    private static void classify(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                 List<String> warnings) throws IOException {
        double cutoff = FollowupSupport.number(opts, "cutoff", 0.75);
        boolean resolve = switch (opts.getOrDefault("mode", "cutoff")) {
            case "cutoff" -> false;
            case "resolve" -> true;
            default -> throw new IOException("Use mode cutoff or resolve");
        };
        var taxa = taxonomy(input(opts, "taxonomy", manifest));
        var json = input(opts, "placements", manifest);
        var fields = fields(json);
        Map<String,String> samples = new LinkedHashMap<>();
        Map<String,Map<String,String>> reads = new LinkedHashMap<>();
        boolean supplied = opts.containsKey("samples");
        if (supplied) {
            var mapping = input(opts, "samples", manifest);
            try (var table = AnalysisFileSupport.open(mapping.path(), TSV, "index", "sample")) {
                for (var row : table) {
                    String key = name(AnalysisFileSupport.field(row, "index"));
                    String sample = name(AnalysisFileSupport.field(row, "sample"));
                    if (key.contains("_") || samples.putIfAbsent(key, sample) != null
                            || reads.putIfAbsent(sample, new LinkedHashMap<>()) != null)
                        throw new IOException("Use unique sample labels and unique indices without underscores");
                }
            }
            mapping.check();
        }
        long groups = 0, unknown = 0, nonUnit = 0, assigned = 0;
        try (var in = reader(json);
             var assignments = VariantScoreAnalysis.output(dir, "assignments.tsv", "sample", "read", "lineage", "confidence")) {
            in.beginObject();
            while (in.hasNext()) {
                if (!in.nextName().equals("placements")) {
                    in.skipValue();
                    continue;
                }
                in.beginArray();
                while (in.hasNext()) {
                    groups++;
                    Group g = group(in, fields);
                    GraftMClassification.Call call;
                    try {
                        call = GraftMClassification.assign(taxa, g.hits, cutoff, resolve);
                    } catch (IllegalArgumentException e) {
                        throw new IOException("Placement group " + groups + ". " + e.getMessage(), e);
                    }
                    nonUnit += g.nonUnit;
                    unknown += call.unknown();
                    String path = String.join("; ", call.lineage());
                    StringJoiner confidence = new StringJoiner(";");
                    call.confidence().forEach(v -> confidence.add(v.toString()));
                    for (String token : g.names) {
                        int i = token.lastIndexOf('_');
                        if (i <= 0 || i == token.length() - 1) throw new IOException("Expected a name ending in _INDEX");
                        String read = name(token.substring(0, i));
                        String index = name(token.substring(i + 1));
                        String sample = supplied ? samples.get(index) : index;
                        if (sample == null) throw new IOException("Missing sample index " + index);
                        if (reads.computeIfAbsent(sample, s -> new LinkedHashMap<>()).putIfAbsent(read, path) != null)
                            throw new IOException("Duplicate read " + read + " in " + sample);
                        assignments.printRecord(sample, read, path, confidence.toString());
                        assigned++;
                    }
                }
                in.endArray();
            }
            in.endObject();
        }
        json.check();
        if (assigned == 0) throw new IOException("No placement groups to assign");
        if (unknown > 0) warnings.add("WARNING. Ignored " + unknown + " unknown or null placement IDs. Check the taxonomy release.");
        if (nonUnit > 0) warnings.add("WARNING. " + nonUnit + " non-unit nm multiplicities. GraftM counts each name once.");
        if (resolve && opts.containsKey("cutoff")) warnings.add("WARNING. Resolve mode ignores the optional rank cutoff.");
        if (reads.containsKey("#ID") || reads.containsKey("ConsensusLineage"))
            throw new IOException("Rename sample labels that conflict with the count-table columns");
        manifest.put("placement_groups", groups);
        manifest.put("assigned_names", assigned);
        manifest.put("unknown_placements", unknown);
        manifest.put("mode", resolve ? "resolve" : "cutoff");
        manifest.put("cutoff", cutoff);
        manifest.put("samples", reads.size());
        // Group by the complete path in sample order, with the first encountered lineage numbered 1.
        Map<String,Map<String,Long>> counts = new LinkedHashMap<>();
        for (var sample : reads.entrySet())
            for (String path : sample.getValue().values())
                counts.computeIfAbsent(path, k -> new LinkedHashMap<>()).merge(sample.getKey(), 1L, Long::sum);
        var header = new ArrayList<>(List.of("#ID"));
        header.addAll(reads.keySet());
        header.add("ConsensusLineage");
        try (var writer = java.nio.file.Files.newBufferedWriter(dir.resolve("combined_count_table.txt"))) {
            writer.write(String.join("\t", header) + "\n");
            int ordinal = 0;
            for (var taxon : counts.entrySet()) {
                writer.write(Integer.toString(++ordinal));
                for (String sample : reads.keySet()) {
                    writer.write('\t');
                    writer.write(Long.toString(taxon.getValue().getOrDefault(sample, 0L)));
                }
                writer.write('\t');
                writer.write(taxon.getKey());
                writer.write('\n');
            }
        }
        manifest.put("lineages", counts.size());
    }
}
