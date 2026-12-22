/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** One label-free artMS comparison. All intermediates belong to one output transaction. */
final class ArtmsQuantification {
    private ArtmsQuantification() {}

    static final Set<String> OPTIONS = Set.of("evidence","keys","contrasts","modification","out");

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        String mode = opts.getOrDefault("modification","AB");
        if (!Set.of("AB","PH").contains(mode)) throw new IOException("Choose AB or PH for --modification");
        var evidence = AnalysisFileSupport.input(opts,"evidence");
        var keys = AnalysisFileSupport.input(opts,"keys");
        var contrasts = AnalysisFileSupport.input(opts,"contrasts");
        String label;
        try (var reader = GwasE2gTsv.open(contrasts.path())) {
            label = reader.readLine();
            if (label == null || !label.matches("[A-Za-z0-9_]+-[A-Za-z0-9_]+") || reader.readLine() != null)
                throw new IOException("Supply one contrast line A-B without a header. Use artms quantify for other designs");
        }
        String[] pair = label.split("-");
        if (pair[0].equals(pair[1])) throw new IOException("Choose two distinct conditions in the contrast");
        ArtmsNative.validateDesign(keys.path(),Set.of(pair));
        ArtmsNative.run("prepare",opts,dir,manifest,warnings);
        manifest.put("modification",mode);
        manifest.put("MSstats_source_version","4.8.7");
        manifest.put("contrast",label);
        Path results = Files.createDirectory(dir.resolve("results"));
        Path weights = dir.resolve("contrast-weights.tsv");
        try (var table = output(dir,"contrast-weights.tsv","Label",pair[0],pair[1])) {
            table.printRecord(label,1,-1);
        }
        Map<String,Object> processing = new LinkedHashMap<>();
        manifest.put("processing",processing);
        var data = MsstatsSummary.summarize(dir.resolve("msstats-input.tsv"),"equalizeMedians",
                results,processing,warnings,true);
        if (data.runs.size() != ((Number)manifest.get("key_rows")).intValue())
            warnings.add("Some run keys were outside this contrast or had no retained evidence. Check msstats-input.tsv.");
        Path runs = results.resolve("protein-runs.tsv");
        if (!MsstatsFixedEffects.compare(runs,weights,results,warnings,manifest))
            throw new IOException("No finite group tests. Check subject counts and residual variation");
        review(results,manifest,warnings);
        ArtmsPlanning.write(results,data.runs,manifest,warnings);
        evidence.check();
        keys.check();
        contrasts.check();
    }

    private static void review(Path results, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var flagged = new TreeSet<String>();
        try (var fits = PhmTables.open(results.resolve("summaries.tsv"),"Protein","status")) {
            for (var row : fits) if (row.get("status").equals("AFT_ITERATION_LIMIT")) flagged.add(row.get("Protein"));
        }
        if (!flagged.isEmpty()) warnings.add(0,"WARNING. Censored regression reached its iteration limit for "
                + flagged.size() + " protein(s), including " + flagged.first() + ". Inspect AFT_ITERATION_LIMIT in "
                + "summaries.tsv. Source tables retain the last estimate. Exclude these fits from interpretation. "
                + "Adjusted p-values and design tables still reflect the original family.");
        int count = 0;
        try (var table = PhmTables.open(results.resolve("comparisons.tsv"),"Protein","pvalue","SE");
             var finite = output(results,"finite-tests.tsv",table.getHeaderNames().toArray(String[]::new))) {
            for (var row : table) {
                if (flagged.contains(row.get("Protein")) || !row.get("issue").equals("NA")) continue;
                if (finite(row.get("pvalue")) && finite(row.get("log2FC")) && finite(row.get("Tvalue"))
                        && finite(row.get("SE")) && Double.parseDouble(row.get("SE")) > 0) {
                    finite.printRecord((Object[])row.values());
                    count++;
                }
            }
        }
        manifest.put("iteration_limit_proteins",flagged.size());
        manifest.put("finite_converged_tests",count);
        if (count == 0) throw new IOException("No finite tests with converged fits. Review missingness and the original workflow");
    }

    private static boolean finite(String value) {
        return !Set.of("NA","NaN","Inf","-Inf").contains(value) && Double.isFinite(Double.parseDouble(value));
    }
}
