/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** A joint set of label-free comparisons. All intermediates belong to one output transaction. */
final class ArtmsQuantification {
    private ArtmsQuantification() {}

    static final Set<String> OPTIONS = Set.of("evidence","keys","contrasts","modification","design","out");

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        String mode = opts.getOrDefault("modification","AB");
        if (!Set.of("AB","PH").contains(mode)) throw new IOException("Choose AB or PH for --modification");
        var evidence = AnalysisFileSupport.input(opts,"evidence");
        var keys = AnalysisFileSupport.input(opts,"keys");
        var contrasts = AnalysisFileSupport.input(opts,"contrasts");
        ArtmsDesign design = ArtmsDesign.read(contrasts.path(),opts.get("design"),dir,manifest);
        ArtmsNative.quantify(opts,dir,manifest,warnings,design);
        manifest.put("modification",mode);
        manifest.put("MSstats_source_version","4.8.7");
        Path results = Files.createDirectory(dir.resolve("results"));
        Path weights = dir.resolve("contrast-weights.tsv");
        Map<String,Object> processing = new LinkedHashMap<>();
        manifest.put("processing",processing);
        var data = MsstatsSummary.summarize(dir.resolve("msstats-input.tsv"),"equalizeMedians",
                results,processing,warnings,true);
        if (data.runs.size() != ((Number)manifest.get("key_rows")).intValue())
            warnings.add("Some run keys were outside this contrast or had no retained evidence. Check msstats-input.tsv.");
        Path runs = results.resolve("protein-runs.tsv");
        design.checkSummaries(data,runs);
        if (!MsstatsFixedEffects.compare(runs,weights,results,warnings,manifest))
            throw new IOException("No finite group tests. Check subject counts and residual variation");
        review(results,manifest,warnings,design);
        if (design.planning) ArtmsPlanning.write(results,data.runs,manifest,warnings);
        else warnings.add("Skipped independent two-group planning, QC and quantification tables. "
                + "Inspect models.tsv and protein-runs.tsv for the joint design.");
        evidence.check();
        keys.check();
        contrasts.check();
    }

    private static void review(Path results, Map<String,Object> manifest, List<String> warnings, ArtmsDesign design) throws IOException {
        var flagged = new TreeSet<String>();
        try (var fits = PhmTables.open(results.resolve("summaries.tsv"),"Protein","status")) {
            for (var row : fits) if (row.get("status").equals("AFT_ITERATION_LIMIT")) flagged.add(row.get("Protein"));
        }
        if (!flagged.isEmpty()) warnings.add(0,"WARNING. Censored regression reached its iteration limit for "
                + flagged.size() + " protein(s), including " + flagged.first() + ". Inspect AFT_ITERATION_LIMIT in "
                + "summaries.tsv. Source tables retain the last estimate. Exclude these fits from interpretation. "
                + "Adjusted p-values still reflect the original family.");
        int count = 0, limited = 0;
        var byLabel = new LinkedHashMap<String,Integer>();
        var terms = new HashMap<String,MsstatsFixedEffects.Weights>();
        for (var contrast : design.contrasts) {
            byLabel.put(contrast.label(),0);
            terms.put(contrast.label(),contrast);
        }
        try (var table = PhmTables.open(results.resolve("comparisons.tsv"),"Protein","pvalue","SE");
             var support = design.paired ? output(results,"paired-support.tsv","Protein","Label","CompleteSubjects") : null;
             var finite = output(results,"finite-tests.tsv",table.getHeaderNames().toArray(String[]::new))) {
            for (var row : table) {
                String label = row.get("Label");
                if (support!=null) {
                    int n = design.completeSubjects(row.get("Protein"),terms.get(label));
                    support.printRecord(row.get("Protein"),label,n);
                    if (n<2) { limited++; continue; }
                }
                if (flagged.contains(row.get("Protein")) || !row.get("issue").equals("NA")) continue;
                if (finite(row.get("pvalue")) && finite(row.get("log2FC")) && finite(row.get("Tvalue"))
                        && finite(row.get("SE")) && Double.parseDouble(row.get("SE")) > 0) {
                    finite.printRecord((Object[])row.values());
                    byLabel.merge(label,1,Integer::sum);
                    count++;
                }
            }
        }
        manifest.put("finite_tests_by_contrast",byLabel);
        if (design.paired) {
            manifest.put("comparisons_below_two_complete_subjects",limited);
            warnings.add("Verify BioReplicate identifies the same subject across conditions. "
                    + "Mixed models use all available summaries. See paired-support.tsv for complete subjects "
                    + "across nonzero weights. Excluded " + limited + " comparisons with fewer than two "
                    + "complete subjects from finite-tests.tsv. Adjustment uses the original contrast family.");
        }
        for (var e : byLabel.entrySet()) if (e.getValue()==0)
            warnings.add("No eligible tests for " + e.getKey() + ". Check group coverage, replication and fit status.");
        manifest.put("iteration_limit_proteins",flagged.size());
        manifest.put("finite_converged_tests",count);
        if (count == 0) throw new IOException("No finite tests with converged fits. Review subject support, missingness and the original workflow");
    }

    private static boolean finite(String value) {
        return !Set.of("NA","NaN","Inf","-Inf").contains(value) && Double.isFinite(Double.parseDouble(value));
    }
}
