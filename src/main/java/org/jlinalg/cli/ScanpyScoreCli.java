/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.singlecell.ScanpyGeneScore;
import org.jlinalg.singlecell.ScanpyGeneScore.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class ScanpyScoreCli {
    private ScanpyScoreCli() {}
    static final String HELP = """
            scanpy-tools score-genes --matrix EXPR --cells CELLS.tsv --sets SETS.tsv --out NEW
              Native Java gene signatures. Supply the prepared expression layer, genes by cells.
              Dense TSV starts with gene then cell IDs. Matrix Market requires --genes GENES.tsv.
              CELLS.tsv needs cell, SETS.tsv needs set and gene, pool and genes tables need gene.
              [--pool POOL.tsv] [--aggregate-by COLUMN] [--version 1.9.1|1.10.4|1.13.0]
              [--ctrl-size 50] [--n-bins 25] [--ctrl-as-ref true|false] [--missing fail|omit]
              [--rng legacy|generator] [--seed 0] [--cell-cycle true|false]
              Defaults follow 1.13.0 Scanpy v1 and legacy seed 0. Use generator for explicit rng.
              Cell cycle needs sets S and G2M and determines control size from the shorter list.
              Read WARNINGS.md and results/controls.tsv before interpreting results/scores.tsv.
            """;
    private static final Set<String> KEYS = Set.of("matrix", "genes", "cells", "sets", "pool", "aggregate-by",
            "version", "ctrl-size", "n-bins", "ctrl-as-ref", "rng", "seed", "cell-cycle", "missing", "out");
    private static final CSVFormat TSV = CSVFormat.TDF.builder()
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args, KEYS);
            return VariantScoreAnalysis.execute("scanpy-tools", "score-genes", o, out, err,
                    (dir, manifest, warnings) -> analyze(o, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scanpy-tools score-genes --help.");
            return 2;
        }
    }

    private static String id(CSVRecord row, String field) throws IOException {
        String s = AnalysisFileSupport.field(row, field);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Remove surrounding whitespace or control characters from " + field);
        return s;
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var pins = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        for (String name : List.of("matrix","cells","sets","genes","pool"))
            if (o.containsKey(name) || !Set.of("genes","pool").contains(name))
                pins.put(name, AnalysisFileSupport.input(o, name));
        String column = o.containsKey("aggregate-by") ? required(o,"aggregate-by") : null;
        var cells = new LinkedHashMap<String,Integer>();
        var groups = new LinkedHashMap<String,List<Integer>>();
        try (var rows = AnalysisFileSupport.open(pins.get("cells").path(), TSV, "cell")) {
            if (column != null && !rows.getHeaderNames().contains(column))
                throw new IOException("Missing aggregation column " + column);
            for (var row : rows) {
                String cell = id(row, "cell");
                int pos = cells.size();
                if (cells.putIfAbsent(cell, pos) != null) throw new IOException("Duplicate cell " + cell);
                if (column != null) groups.computeIfAbsent(id(row,column), k -> new ArrayList<>()).add(pos);
            }
        }
        var sets = new LinkedHashMap<String,List<String>>();
        try (var rows = AnalysisFileSupport.open(pins.get("sets").path(), TSV, "set", "gene")) {
            for (var row : rows) sets.computeIfAbsent(id(row, "set"), k -> new ArrayList<>()).add(id(row,"gene"));
        }
        if (sets.isEmpty()) throw new IOException("Supply at least one gene set");
        List<String> pool = null;
        if (pins.containsKey("pool")) {
            pool = new ArrayList<>();
            try (var rows = AnalysisFileSupport.open(pins.get("pool").path(), TSV, "gene")) {
                for (var row : rows) pool.add(id(row,"gene"));
            }
        }
        boolean cycle = bool(o,"cell-cycle",false);
        if (cycle && (o.containsKey("ctrl-size") || !sets.keySet().equals(Set.of("S","G2M"))))
            throw new IOException("For cell cycle supply exactly S and G2M sets and omit --ctrl-size");
        int size = cycle ? Math.min(sets.get("S").size(), sets.get("G2M").size())
                : integer(o,"ctrl-size",50,1,Integer.MAX_VALUE);
        String version = o.getOrDefault("version","1.13.0");
        Edition edition = switch (version) {
            case "1.9.1" -> Edition.V191;
            case "1.10.4" -> Edition.V1104;
            case "1.13.0" -> Edition.V1130;
            default -> throw new IOException("Use --version 1.9.1, 1.10.4 or 1.13.0");
        };
        boolean generator = switch (o.getOrDefault("rng","legacy")) {
            case "legacy" -> false;
            case "generator" -> true;
            default -> throw new IOException("Use --rng legacy or generator");
        };
        boolean omit = switch (o.getOrDefault("missing","fail")) {
            case "fail" -> false;
            case "omit" -> true;
            default -> throw new IOException("Use --missing fail or omit");
        };
        long seed;
        try { seed = Long.parseLong(o.getOrDefault("seed","0")); }
        catch (NumberFormatException ex) { throw new IOException("Use an integer --seed between 0 and 4294967295"); }
        var opt = new Options(edition, integer(o,"n-bins",25,2,Integer.MAX_VALUE),
                size, bool(o,"ctrl-as-ref",true), generator, seed);
        Path matrix = pins.get("matrix").path();
        Path genes = pins.containsKey("genes") ? pins.get("genes").path() : null;
        var means = new LinkedHashMap<String,Double>();
        long[] missing = {0};
        ScanpyMarkerMatrix.read(matrix, genes, cells, omit, (gene,v,indices) -> {
            if (omit) for (double x : v) if (Double.isNaN(x)) missing[0]++;
            means.put(gene, ScanpyGeneScore.mean(cells.size(), indices, v));
        });
        for (var pin : pins.values()) pin.check();
        var plan = new ScanpyGeneScore(means, pool, opt);
        warnings.add("Scores depend on the supplied expression layer, gene pool, seed and control policy. "
                + "Check results/controls.tsv. A score is not a significance test.");
        warnings.addAll(plan.warnings());
        if (missing[0] > 0) warnings.add("Omitted " + missing[0] + " explicit NaN entries. Check per-cell denominators.");
        Path folder = Files.createDirectory(dir.resolve("results"));
        var accumulators = new LinkedHashMap<String,Accumulator>();
        var users = new HashMap<String,List<Accumulator>>();
        try (var ctrl = VariantScoreAnalysis.output(folder,"controls.tsv","set","gene","bin");
             var target = VariantScoreAnalysis.output(folder,"targets.tsv","set","gene")) {
            for (var entry : sets.entrySet()) {
                String name = entry.getKey();
                Selection s;
                try { s = plan.select(entry.getValue()); }
                catch (IllegalArgumentException e) { throw new IOException("Set " + name + ". " + e.getMessage(), e); }
                if (!s.ignored().isEmpty()) warnings.add(name + " ignored unmeasured genes " + s.ignored());
                if (new HashSet<>(entry.getValue()).size() != entry.getValue().size())
                    warnings.add(name + " has repeated targets. Each contributes once to its mean.");
                if (!s.emptyBins().isEmpty()) warnings.add(name + " has no retained controls in bins "
                        + s.emptyBins().stream().map(plan::binLabel).toList() + ". Review the pool and bin count.");
                var acc = new Accumulator(s,cells.size());
                accumulators.put(name,acc);
                for (String gene : s.targets()) {
                    target.printRecord(name,gene);
                    users.computeIfAbsent(gene,k -> new ArrayList<>()).add(acc);
                }
                for (var pair : s.controls().entrySet()) {
                    ctrl.printRecord(name,pair.getKey(),plan.binLabel(pair.getValue()));
                    users.computeIfAbsent(pair.getKey(),k -> new ArrayList<>()).add(acc);
                }
            }
        }
        ScanpyMarkerMatrix.read(matrix, genes, cells, omit, (gene,v,indices) -> {
            for (var acc : users.getOrDefault(gene,List.of())) acc.accept(gene,indices,v);
        });
        var hashes = new LinkedHashMap<String,String>();
        for (var e : pins.entrySet()) {
            e.getValue().check();
            hashes.put(e.getKey(), e.getValue().sha256());
        }
        emit(folder,cells,groups,accumulators,cycle);
        manifest.put("engine","native-java-scanpy-score-genes");
        manifest.put("scanpy_version",version);
        manifest.put("scoring_input_sha256",hashes);
        manifest.put("rng",generator ? "generator" : "legacy");
        manifest.put("seed",seed);
        manifest.put("ctrl_as_ref",opt.ctrlAsRef());
        manifest.put("ctrl_size",size);
        manifest.put("n_bins",opt.bins());
        manifest.put("bin_width",plan.binWidth());
        manifest.put("pool_genes",plan.poolSize());
        manifest.put("sets",sets.size());
        manifest.put("cells",cells.size());
        manifest.put("score_rows",(long)sets.size()*cells.size());
        manifest.put("omitted_nan",missing[0]);
    }

    private static void emit(Path folder, Map<String,Integer> cells, Map<String,List<Integer>> groups,
                             Map<String,Accumulator> scores, boolean cycle) throws IOException {
        try (var out = VariantScoreAnalysis.output(folder,"scores.tsv","set","cell","score",
                     "target_mean","control_mean","n_targets","n_controls");
             var aggregate = groups.isEmpty() ? null :
                     VariantScoreAnalysis.output(folder,"medians.tsv","set","group","n_cells","median")) {
            for (var set : scores.entrySet()) {
                double[] values = new double[cells.size()];
                for (var cell : cells.entrySet()) {
                    int i = cell.getValue();
                    Score s;
                    try { s = set.getValue().score(i); }
                    catch (IllegalArgumentException e) {
                        throw new IOException("Set " + set.getKey() + ", cell " + cell.getKey() + ". " + e.getMessage(), e);
                    }
                    values[i] = s.value();
                    out.printRecord(set.getKey(),cell.getKey(),s.value(),s.targetMean(),s.controlMean(),s.targets(),s.controls());
                }
                for (var group : groups.entrySet()) {
                    double[] x = group.getValue().stream().mapToDouble(i -> values[i]).sorted().toArray();
                    int mid = x.length / 2;
                    double median = x.length % 2 == 1 ? x[mid] : x[mid-1] / 2 + x[mid] / 2;
                    aggregate.printRecord(set.getKey(),group.getKey(),x.length,median);
                }
            }
        }
        if (cycle) try (var out = VariantScoreAnalysis.output(folder,"phases.tsv","cell","phase")) {
            for (var cell : cells.entrySet()) {
                int i = cell.getValue();
                out.printRecord(cell.getKey(),ScanpyGeneScore.phase(scores.get("S").score(i).value(),
                        scores.get("G2M").score(i).value()));
            }
        }
    }
}
