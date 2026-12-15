/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVRecord;

final class GeneOverlapInputs {
    private GeneOverlapInputs() {}
    record NamedSet(String name, GeneOverlapNative.GeneSet genes) {}

    private static boolean missing(CSVRecord row, int column) throws IOException {
        if (column < 0) return false;
        return switch (row.get(column).toLowerCase(java.util.Locale.ROOT)) {
            case "", "false" -> false;
            case "true" -> true;
            default -> throw new IOException("Use true, false or blank in the missing column on record " + row.getRecordNumber());
        };
    }

    static List<NamedSet> read(Path path) throws IOException {
        var groups = new LinkedHashMap<String,List<String>>();
        try (var table = MilopyTable.open(path)) {
            int set = table.column("set"), gene = table.column("gene"), marker = table.header.indexOf("missing");
            if (table.header.size() != (marker < 0 ? 2 : 3)) throw new IOException("Supply set, gene and optionally missing columns");
            for (CSVRecord row; (row = table.next()) != null;) {
                String name = row.get(set);
                if (name.isEmpty()) throw new IOException("A set name is empty on record " + row.getRecordNumber());
                var genes = groups.computeIfAbsent(name, ignored -> new ArrayList<>());
                if (!missing(row,marker)) genes.add(row.get(gene));
            }
        }
        if (groups.isEmpty()) throw new IOException("Provide at least one named set in " + path.getFileName());
        return groups.entrySet().stream().map(e -> new NamedSet(e.getKey(),GeneOverlapNative.prepare(e.getValue()))).toList();
    }

    static Map<String,String> resolveUniverse(Map<String,String> options, Map<String,Object> manifest) throws IOException {
        if (!options.containsKey("universe")) return options;
        if (options.containsKey("genome-size")) throw new IOException("Choose either --universe or --genome-size");
        var universe = new HashSet<String>();
        try (var table = MilopyTable.open(GgdistData.file(options,"universe",manifest))) {
            int column = table.column("gene"), marker = table.header.indexOf("missing");
            for (CSVRecord row; (row = table.next()) != null;)
                if (!missing(row,marker)) universe.add(row.get(column));
        }
        for (String axis : List.of("sets-a","sets-b")) {
            if (!options.containsKey(axis)) continue;
            for (var set : read(GgdistData.file(options,axis,manifest)))
                for (String gene : set.genes().ids())
                    if (!universe.contains(gene))
                        throw new IOException("Set " + set.name() + " contains '" + gene +
                                "' outside --universe. Check the identifier namespace and background membership");
        }
        manifest.put("universe_distinct_genes",universe.size());
        var resolved = new LinkedHashMap<>(options);
        resolved.remove("universe");
        resolved.put("genome-size",Integer.toString(universe.size()));
        return resolved;
    }

    static int genomeSize(Map<String,String> options, List<String> warnings) {
        int background = switch (options.getOrDefault("spec","mm9.gene")) {
            case "mm9.gene" -> 23000;
            case "hg19.gene" -> 25000;
            case "rn4.gene" -> 17000;
            default -> throw new IllegalArgumentException("Choose --spec mm9.gene, hg19.gene or rn4.gene");
        };
        if (options.containsKey("genome-size")) {
            if (options.containsKey("spec")) warnings.add("Explicit background size takes precedence over the species preset.");
            return FollowupSupport.integer(options,"genome-size",0,0,Integer.MAX_VALUE);
        }
        if (!options.containsKey("spec")) warnings.add("Using the GeneOverlap default mouse background of 23,000. Supply the study background with --universe or --genome-size when appropriate.");
        return background;
    }
}
