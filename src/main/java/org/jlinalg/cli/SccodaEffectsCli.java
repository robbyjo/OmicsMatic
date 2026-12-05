/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Reevaluate scCODA release 0.1.9 posterior effects at a supplied expected FDR. */
final class SccodaEffectsCli {
    private static final String HELP = """
            sccoda effects --statistics effect-statistics.tsv[.gz] --out NEW_DIR
                [--fdr 0.05] [--reference CELL_TYPE] [--beta-draws chain0.tsv.gz]
            Use the full covariate-by-cell-type table from the original fitted model.
            Statistics columns: covariate, cell_type, intercept, inclusion_probability, mean_nonzero, mean_sample_total.
            With --beta-draws you may omit inclusion_probability and mean_nonzero. Draw columns are
            covariate, cell_type, draw_0, draw_1, ... in the same effect order, one original chain only.
            Outputs are results/effects.tsv and results/threshold.tsv; see WARNINGS.md when present.
            """;
    private static final Set<String> KEYS = Set.of("statistics","out","fdr","reference","beta-draws");
    private SccodaEffectsCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var dest = destination(args);
            int[] code = {2};
            transaction(Map.of("out",dest),"sccoda-effects",(dir,manifest) -> {
                var warnings = new ArrayList<String>();
                manifest.put("implementation","native-java");
                manifest.put("sccoda_version","0.1.9");
                try {
                    var opts = options(args,KEYS);
                    manifest.put("options",opts);
                    double target = Double.parseDouble(opts.getOrDefault("fdr","0.05"));
                    Path stats = Path.of(required(opts,"statistics"));
                    Path draws = opts.containsKey("beta-draws") ? Path.of(opts.get("beta-draws")) : null;
                    var before = digests(stats,draws);
                    manifest.put("input_sha256",before);
                    var result = SccodaEffects.calculate(stats,draws,target,opts.get("reference"));
                    var after = digests(stats,draws);
                    manifest.put("input_sha256_after",after);
                    if (!before.equals(after)) throw new IOException("The statistics or draws changed during analysis. Supply immutable completed fit exports.");
                    var threshold = result.threshold();
                    if (threshold.fallback()) warnings.add("WARNING. No positive candidate had estimated FDR strictly below the target. "
                            + "The original fallback threshold is 1, and fully included effects can still be credible.");
                    if (result.nonfiniteDraws()>0) warnings.add("WARNING. The draw table contains " + result.nonfiniteDraws()
                            + " nonfinite beta observations. Original inclusion counting retains NaN draws in the denominator. Inspect the fitted chain.");
                    int nonfinite=0;
                    for (var e : result.effects()) {
                        if (!Double.isFinite(e.input().inclusion()) || !Double.isFinite(e.input().nonzero())
                                || !Double.isFinite(e.parameter()) || !Double.isFinite(e.expected())
                                || !Double.isFinite(e.baseline()) || !Double.isFinite(e.logFold())) nonfinite++;
                    }
                    if (nonfinite>0) warnings.add("WARNING. "+nonfinite+" effect rows contain nonfinite statistics or results. "
                            + "Inspect posterior quality and the observed sample total before interpreting these rows.");
                    write(dir,result,target);
                    manifest.put("effect_rows",result.effects().size());
                    manifest.put("draws_per_effect",result.draws());
                    manifest.put("analysis_status",warnings.isEmpty() ? "completed" : "completed-with-warnings");
                    code[0]=0;
                } catch (NoSuchFileException | AccessDeniedException e) {
                    warnings.add("SKIP3. Restore the readable posterior statistics and optional beta draws, then retry: " + e.getMessage());
                    manifest.put("analysis_status","skipped"); code[0]=3;
                } catch (IOException | IllegalArgumentException e) {
                    warnings.add("FAIL2. "+e.getMessage()+" Check the complete ordered posterior tables and settings, then retry in a new directory.");
                    manifest.put("analysis_status","failed");
                }
                if (code[0]!=0 && Files.isDirectory(dir.resolve("results"))) {
                    Files.deleteIfExists(dir.resolve("results/effects.tsv"));
                    Files.deleteIfExists(dir.resolve("results/threshold.tsv"));
                    Files.delete(dir.resolve("results"));
                }
                if (!warnings.isEmpty()) {
                    Files.writeString(dir.resolve("WARNINGS.md"),"# scCODA posterior effects\n\n"+String.join("\n\n",warnings)+"\n");
                    warnings.forEach(err::println);
                }
            });
            if (code[0]==0) out.println("Wrote posterior effects to "+Path.of(dest,"results","effects.tsv"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+" Check sccoda effects --help and select a new writable output directory.");
            return 2;
        }
    }

    private static void write(Path dir,SccodaEffects.Result result,double target) throws IOException {
        Path output=Files.createDirectory(dir.resolve("results"));
        try (var tab=Files.newBufferedWriter(output.resolve("effects.tsv"))) {
            row(tab,new String[]{"covariate","cell_type","intercept","inclusion_probability","mean_nonzero","final_parameter",
                    "credible_effect","baseline_expected_sample","expected_sample","log2_fold_change"});
            for (var e : result.effects()) {
                var z=e.input();
                row(tab,new String[]{z.covariate(),z.type(),num(z.intercept()),num(z.inclusion()),num(z.nonzero()),
                        num(e.parameter()),Boolean.toString(e.credible()),num(e.baseline()),num(e.expected()),num(e.logFold())});
            }
        }
        var threshold=result.threshold();
        try (var t=Files.newBufferedWriter(output.resolve("threshold.tsv"))) {
            row(t,new String[]{"target_fdr","candidate_probability","estimated_fdr_at_candidate","applied_threshold","used_fallback"});
            row(t,new String[]{num(target),num(threshold.candidate()),num(threshold.estimatedFdr()),num(threshold.applied()),
                    Boolean.toString(threshold.fallback())});
        }
    }

    private static String num(double v) { return Double.toString(v); }

    private static Map<String,String> digests(Path stats, Path draws) throws IOException {
        var hashes=new LinkedHashMap<String,String>();
        hashes.put("statistics",hash(stats));
        if (draws!=null) hashes.put("beta-draws",hash(draws));
        return hashes;
    }

    private static String destination(String[] args) {
        String path=null;
        for (int i=0;i<args.length;i++) {
            if (!"--out".equals(args[i])) continue;
            if (path!=null || ++i>=args.length || args[i].startsWith("--") || args[i].isBlank())
                throw new IllegalArgumentException("Supply exactly one --out NEW_DIR.");
            path=args[i];
        }
        if (path==null) throw new IllegalArgumentException("--out NEW_DIR is required.");
        return path;
    }
}
