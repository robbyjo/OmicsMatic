/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Original benchmark: Copyright (c) 2025 Engreitz Lab, MIT. */
package org.jlinalg.cli;

import jdistlib.Normal;
import org.jlinalg.gwas.GwasE2gGeneLinking;
import org.jlinalg.gwas.GwasE2gGeneLinking.Counts;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

final class GwasE2gBenchmarkCli {
    private GwasE2gBenchmarkCli() { }
    private static final String HELP = """
        GWAS_E2G_benchmarking v1.0, native Java evaluation
        gwas-e2g-benchmark link --genes SILVER.tsv --intersections OVERLAPS.tsv --method NAME
            --biosample NAME [--group true|false] [--pred-genes 2] [--pops-genes 2] [--alpha 0.05] --out NEW_DIR
        gwas-e2g-benchmark baseline --genes SILVER.tsv --tss TSS.bed [--pops-genes 2] [--alpha 0.05] --out NEW_DIR
        gwas-e2g-benchmark overlap|curve|pool --help
        The silver-standard TSV uses Disease, CredibleSet, TargetGene, truth and POPS.Score.
        Baseline also uses PromoterDistanceToBestSNP and column 4 of the original eight-column TSS BED.
        Link takes variant/prediction intersections with trait, CredibleSet, TargetGene and predScore.
        Pass each original intersection file as supplied: individual files can be unthresholded, group files thresholded.
        Supply the original combined intersection for a biosample group and set --group true.
        Results cover each represented trait. See results.tsv for original metrics and rankings.tsv for individual genes.
        Gzip is supported. Missing inputs return SKIP3. Invalid input or an existing output returns FAIL2.
        """;
    private static final String[] METRICS = {"recall", "precision", "recall_adjust", "SE_recall",
            "CI_recall_low", "CI_recall_high", "precision_adjust", "SE_precision", "CI_precision_low", "CI_precision_high"};
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length != 0 && Set.of("overlap","curve","pool").contains(args[0])) {
            return GwasE2gOverlapCli.run(args, out, err);
        }
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        if (Arrays.equals(args, new String[]{"--version"})) {
            out.println("GWAS_E2G_benchmarking v1.0 (native Java)");
            return 0;
        }
        try {
            String mode = args[0];
            boolean baseline = mode.equals("baseline");
            if (!baseline && !mode.equals("link")) throw new IllegalArgumentException("Unknown operation " + mode);
            Set<String> allowed = new HashSet<>(Set.of("genes","pops-genes","alpha","p-value","out"));
            allowed.addAll(baseline ? Set.of("tss") : Set.of("intersections","method","biosample","pred-genes","group"));
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            Path genes = Path.of(FollowupSupport.required(options, "genes"));
            Path other = Path.of(FollowupSupport.required(options, baseline ? "tss" : "intersections"));
            String method = baseline ? "" : label(options,"method");
            String biosample = baseline ? "" : label(options,"biosample");
            boolean group = FollowupSupport.bool(options,"group",false);
            int pops = FollowupSupport.integer(options,"pops-genes",2,1,Integer.MAX_VALUE);
            int pred = FollowupSupport.integer(options,"pred-genes",2,1,Integer.MAX_VALUE);
            if (options.containsKey("alpha") && options.containsKey("p-value")) {
                throw new IllegalArgumentException("Specify --alpha only once");
            }
            double alpha = FollowupSupport.number(options,options.containsKey("p-value") ? "p-value" : "alpha",0.05);
            if (alpha <= 0 || alpha >= 1) throw new IllegalArgumentException("--alpha must be strictly between zero and one");
            int[] code = {0};
            FollowupSupport.transaction(options, "gwas-e2g-benchmark-" + mode, (stage, manifest) -> {
                manifest.put("source_version","v1.0");
                manifest.put("source_commit","c43bee694c6abfa1cf54477fc433ba8e370ded18");
                manifest.put("arguments",List.of(args));
                try {
                    for (Path path : List.of(genes,other)) {
                        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new NoSuchFileException(path.toString());
                    }
                    Set<String> universe = baseline ? tssGenes(other) : null;
                    GwasE2gGeneLinking.Study study = readGenes(genes, universe);
                    if (!baseline) readIntersections(other, study);
                    List<Counts> results;
                    try (var w = Files.newBufferedWriter(stage.resolve("rankings.tsv"))) {
                        w.write("trait\tCredibleSet\tTargetGene\tmethod\tscore\trank\tselected\ttruth\tinTopPoPS\n");
                        GwasE2gGeneLinking.RankSink sink = r -> FollowupSupport.row(w, new String[]{
                                r.trait(),r.credibleSet(),r.gene(),r.method(),format(r.score()),Integer.toString(r.rank()),
                                logical(r.selected()),logical(r.inTruth()),logical(r.inTopPops())});
                        results = baseline ? study.baselines(pops,sink) : study.links(method,pred,pops,sink);
                    }
                    if (results.isEmpty()) {
                        throw new IOException(baseline ? "No silver-standard trait remains in the TSS gene universe" :
                                "No intersection trait matches the silver-standard gene table");
                    }
                    writeResults(stage.resolve("results.tsv"),results,biosample,group,baseline,alpha);
                    manifest.put("input_sha256", Map.of("genes",FollowupSupport.hash(genes),
                            baseline ? "tss" : "intersections",FollowupSupport.hash(other)));
                    manifest.put("result_rows",results.size());
                    manifest.put("analysis_status","completed");
                } catch (IOException | IllegalArgumentException problem) {
                    code[0] = problem instanceof NoSuchFileException || problem instanceof AccessDeniedException ? 3 : 2;
                    Files.deleteIfExists(stage.resolve("rankings.tsv"));
                    Files.deleteIfExists(stage.resolve("results.tsv"));
                    String message = code[0] == 3 ? "SKIP3. Supply a readable benchmark input file. " :
                            "FAIL2. Correct the reported benchmark data or options. ";
                    message += problem.getMessage() + ". Retry with a new output directory.";
                    Files.writeString(stage.resolve("WARNINGS.md"),message + "\n");
                    manifest.put("analysis_status",code[0] == 3 ? "skipped" : "failed");
                    err.println(message);
                }
            });
            if (code[0] == 0) out.println("Wrote GWAS E2G " + mode + " results to " + options.get("out"));
            return code[0];
        } catch (Exception problem) {
            err.println("FAIL2. " + problem.getMessage() + ". See gwas-e2g-benchmark --help and choose a new output directory.");
            return 2;
        }
    }

    private static String label(Map<String,String> options, String key) {
        String value = FollowupSupport.required(options,key);
        if (value.chars().anyMatch(Character::isISOControl)) throw new IllegalArgumentException("Invalid control character in --" + key);
        return value;
    }
    private static double numeric(GwasE2gTsv input, String field) throws IOException {
        String raw = input.get(field);
        if (raw.isEmpty() || raw.equals("NA") || raw.equals("NaN")) return Double.NaN;
        if (raw.equals("Inf")) return Double.POSITIVE_INFINITY;
        if (raw.equals("-Inf")) return Double.NEGATIVE_INFINITY;
        try { return Double.parseDouble(raw); }
        catch (NumberFormatException bad) { throw new IOException("Line " + input.line() + ": invalid " + field + " value " + raw, bad); }
    }
    private static String logical(boolean value) { return value ? "TRUE" : "FALSE"; }
    private static String format(double value) {
        if (Double.isNaN(value)) return "NA";
        if (value == Double.POSITIVE_INFINITY) return "Inf";
        if (value == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(value);
    }

    private static Set<String> tssGenes(Path file) throws IOException {
        Set<String> result = new HashSet<>();
        try (BufferedReader reader = GwasE2gTsv.open(file)) {
            String row;
            long line = 0;
            while ((row = reader.readLine()) != null) {
                line++;
                String[] fields = row.split("\t",-1);
                if (fields.length != 8) throw new IOException(file + ":" + line + " needs eight original TSS BED columns");
                result.add(fields[3]);
            }
        }
        return result;
    }

    private static GwasE2gGeneLinking.Study readGenes(Path file, Set<String> universe) throws IOException {
        GwasE2gGeneLinking.Study study = new GwasE2gGeneLinking.Study();
        List<String> fields = new ArrayList<>(List.of("Disease","CredibleSet","TargetGene","truth","POPS.Score"));
        if (universe != null) fields.add("PromoterDistanceToBestSNP");
        try (var input = new GwasE2gTsv(file,fields.toArray(String[]::new))) {
            while (input.next()) {
                String gene = input.get("TargetGene");
                if (universe != null && !universe.contains(gene)) continue;
                boolean truth = switch (input.get("truth").toUpperCase(Locale.ROOT)) {
                    case "TRUE","T","1" -> true;
                    case "FALSE","F","0","NA","" -> false;
                    default -> throw new IOException(file + ":" + input.line() + ": invalid truth indicator");
                };
                study.candidate(input.get("Disease"),input.get("CredibleSet"),gene,truth,numeric(input,"POPS.Score"),
                        universe == null ? Double.NaN : numeric(input,"PromoterDistanceToBestSNP"));
            }
        }
        return study;
    }
    private static void readIntersections(Path file, GwasE2gGeneLinking.Study study) throws IOException {
        try (var input = new GwasE2gTsv(file,"trait","CredibleSet","TargetGene","predScore")) {
            while (input.next()) study.intersection(input.get("trait"),input.get("CredibleSet"),input.get("TargetGene"),numeric(input,"predScore"));
        }
    }

    private static void writeResults(Path file, List<Counts> rows, String biosample, boolean group,
                                     boolean baseline, double alpha) throws IOException {
        List<String> header = new ArrayList<>(baseline ? List.of("trait","method","nCredibleSetsWithPredictions",
                "nCredibleSetGenePredictions","nCredibleSetGenePredictionsCorrect") :
                List.of("trait","biosample","group","intersectPoPS","nCredibleSetsOverlappingEnhancers",
                        "nCredibleSetsOverlappingEnhancersAnyGene","nCredibleSetsOverlappingEnhancersCorrectGene"));
        header.add("nCredibleSetsTotal");
        header.addAll(List.of(METRICS));
        if (!baseline) header.add("method");
        double z = Normal.quantile(alpha / 2,0,1,false,false);
        try (var out = Files.newBufferedWriter(file)) {
            FollowupSupport.row(out,header.toArray(String[]::new));
            for (Counts r : rows) {
                List<String> values = new ArrayList<>();
                values.add(r.trait());
                if (baseline) values.add(r.method());
                else values.addAll(List.of(biosample,logical(group),logical(r.intersectPops())));
                for (long v : new long[]{r.truthPairsCovered(),r.predictedPairs(),r.correct(),r.sets()}) values.add(Long.toString(v));
                Map<String,String> stats = new LinkedHashMap<>();
                GwasE2gMetrics.writeRate(stats,"recall",r.correct(),r.sets(),z);
                GwasE2gMetrics.writeRate(stats,"precision",r.correct(),r.predictedPairs(),z);
                if (!baseline && r.predictedPairs() == 0) {
                    // evaluate_gene_linking.R replaces undefined precision by zero before computing its limits.
                    stats.put("precision","0");
                    stats.put("CI_precision_low",format(-z * 0.25));
                    stats.put("CI_precision_high",format(z * 0.25));
                }
                for (String field : METRICS) {
                    String value = stats.get(field);
                    values.add(!baseline && value.equals("NA") ? "0" : value);
                }
                if (!baseline) values.add(r.method());
                FollowupSupport.row(out,values.toArray(String[]::new));
            }
        }
    }
}
