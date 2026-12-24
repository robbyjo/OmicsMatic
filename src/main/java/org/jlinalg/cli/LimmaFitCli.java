/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.differential.LimmaEmpiricalBayes;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Matched feature and sample matrices to complete moderated inference tables. */
final class LimmaFitCli {
    private LimmaFitCli() {}

    static final String HELP = """
        limma-tools fit --expression TSV --design TSV [--weights TSV] [--contrasts TSV]
          [--trend true|false] [--test ebayes|treat] [--lfc NUMBER] --out NEW_DIR
        Java linear models for complete log expression, intensities or other continuous values.
        Use feature then sample IDs for expression and positive precision weights, sample then
        terms for design and term then tests for contrasts. Keep the exact feature, sample and
        term order. Include any intercept and paired subject terms. Default tests all terms.
        limma 3.68.5 common residual df, nonrobust, independent errors. Trend defaults to false.
        TREAT requires an absolute threshold in effect units via --lfc. BH per test across rows.
        SKIP3. Restore missing files. FAIL2. Check names, values, rank and options. Use a new
        output path and read WARNINGS.md. See docs/literature/limma-fit.md.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        Map<String,String> opts;
        try {
            opts = FollowupSupport.options(args, Set.of("expression","design","weights","contrasts",
                    "trend","test","lfc","out"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See limma-tools fit --help.");
            return 2;
        }
        return execute("limma-tools", "fit", opts, out, err, (dir, manifest, warnings) -> {
            String test = opts.getOrDefault("test","ebayes");
            String trend = opts.getOrDefault("trend","false");
            if (!Set.of("true","false").contains(trend)) throw new IOException("Choose --trend true or false");
            if (!Set.of("ebayes","treat").contains(test) || test.equals("treat") != opts.containsKey("lfc"))
                throw new IOException("Choose --test ebayes without --lfc or --test treat with --lfc");
            Double lfc = test.equals("treat") ? number(opts.get("lfc"),"lfc") : null;
            Map<String,Pin> pins = new LinkedHashMap<>();
            for (String key : List.of("expression","design","weights","contrasts"))
                if (key.equals("expression") || key.equals("design") || opts.containsKey(key))
                    pins.put(key, input(opts,key));
            var y = LimmaVoom.numericMatrix(pins.get("expression"), "feature", null);
            var x = LimmaVoom.numericMatrix(pins.get("design"), "sample", y.columns());
            var w = pins.containsKey("weights")
                    ? LimmaVoom.numericMatrix(pins.get("weights"), "feature", y.ids()) : null;
            if (w != null && !w.columns().equals(y.columns()))
                throw new IOException("Match precision weight sample IDs and order to expression");
            var c = pins.containsKey("contrasts")
                    ? LimmaVoom.numericMatrix(pins.get("contrasts"), "term", x.columns()) : null;
            var names = c == null ? x.columns() : c.columns();
            if (x.columns().size() > 512 || (long)y.ids().size() * names.size() > 10_000_000)
                throw new IOException("Exceeded 512 design terms or 10 million reported effects. Keep the full family");
            var result = LimmaEmpiricalBayes.fit(y.values(), x.values(), w == null ? null : w.values(),
                    c == null ? null : c.values(), Boolean.parseBoolean(trend), lfc);
            warnings.addAll(result.warnings());
            if (y.ids().size() < 3)
                warnings.add("Fewer than three features. limma returns unmoderated variances. Check the input family.");
            if (w != null && (c != null || names.size() > 1))
                warnings.add("Weighted models use common design correlations for contrasts and joint tests. "
                        + "For nonorthogonal designs, refit the effect as a design coefficient to check this approximation.");
            if (c == null && names.size() > 1)
                warnings.add("Testing all design terms, including nuisance terms and any intercept. "
                        + "Specify --contrasts for a joint test of selected effects.");
            if (result.joint() != null && result.joint().rank() < names.size())
                warnings.add("Some test directions fell below the relative eigenvalue cutoff. Review joint.tsv and the design.");
            write(dir, y.ids(), names, result);
            checkInputs(pins, manifest);
            manifest.put("profile","limma 3.68.5 independent complete observations, common df, nonrobust");
            manifest.put("inference",test);
            manifest.put("trend",Boolean.parseBoolean(trend));
            if (lfc != null) manifest.put("lfc",lfc);
            manifest.put("adjustment","Benjamini-Hochberg per test, full feature family");
            manifest.put("features",y.ids().size());
            manifest.put("samples",y.columns().size());
            manifest.put("tests",names);
            manifest.put("residual_df",result.fit().residualDf());
        });
    }

    private static Object df(double value) {
        return Double.isInfinite(value) ? "Inf" : value;
    }

    private static void write(Path dir, List<String> ids, List<String> names, LimmaEmpiricalBayes.Result r)
            throws IOException {
        var fit = r.fit();
        try (var rows = output(dir,"results.tsv","feature","test","estimate","unscaled_se","moderated_se",
                     "t","p","p_bh","B","effect_prior");
             var models = output(dir,"variance.tsv","feature","mean","df_residual","variance","df_prior",
                     "prior","posterior","df_total")) {
            for (int i = 0; i < ids.size(); i++) {
                models.printRecord(ids.get(i),fit.averages()[i],fit.residualDf(),fit.variances()[i],df(r.priorDf()),
                        r.prior()[r.prior().length == 1 ? 0 : i],r.posterior()[i],r.totalDf());
                for (int j = 0; j < names.size(); j++) {
                    double u = fit.unscaled()[i][j];
                    rows.printRecord(ids.get(i),names.get(j),fit.coefficients()[i][j],u,u * Math.sqrt(r.posterior()[i]),
                            r.t()[i][j],r.p()[i][j],r.adjusted()[i][j],r.logOdds() == null ? "NA" : r.logOdds()[i][j],
                            r.effectPrior() == null ? "NA" : r.effectPrior()[j]);
                }
            }
        }
        var joint = r.joint();
        if (joint != null) {
            try (var f = output(dir,"joint.tsv","feature","df1","df2","F","p","p_bh")) {
                for (int i = 0; i < ids.size(); i++)
                    f.printRecord(ids.get(i),joint.rank(),df(joint.df()),joint.statistic()[i],joint.p()[i],joint.adjusted()[i]);
            }
        }
    }

    private static void checkInputs(Map<String,Pin> pins, Map<String,Object> manifest) throws IOException {
        Map<String,String> hashes = new LinkedHashMap<>();
        for (var e : pins.entrySet()) {
            Pin pin = e.getValue();
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256()))
                throw new IOException("Input changed during analysis. Restore " + pin.path());
            pin.check();
            hashes.put(e.getKey(), pin.sha256());
        }
        manifest.put("inputs_sha256",hashes);
    }

    static final String DECIDE_HELP = """
        limma-tools decide --p-values TSV --effects TSV [--family separate|global|hierarchical]
          [--alpha NUMBER] [--lfc NUMBER] --out NEW_DIR
        Apply BH and sign calls to complete matrices with feature then matching test columns.
        Defaults are separate, 0.05 and 0. An absolute effect filter differs from TREAT.
        SKIP3. Restore missing inputs. FAIL2. Check values, names and order. Retry in a new directory.
        """;

    static int decide(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(DECIDE_HELP);
            return 0;
        }
        Map<String,String> opts;
        try {
            opts = FollowupSupport.options(args, Set.of("p-values","effects","family","alpha","lfc","out"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See limma-tools decide --help.");
            return 2;
        }
        return execute("limma-tools","decide",opts,out,err,(dir,manifest,warnings) -> {
            var source = input(opts,"p-values");
            var effects = input(opts,"effects");
            var p = LimmaVoom.numericMatrix(source,"feature",null);
            var b = LimmaVoom.numericMatrix(effects,"feature",p.ids());
            if (!p.columns().equals(b.columns())) throw new IOException("Match test IDs and order");
            if ((long)p.ids().size() * p.columns().size() > 10_000_000)
                throw new IOException("Exceeded 10 million tests. Keep the full family");
            var family = switch (opts.getOrDefault("family","separate")) {
                case "separate" -> LimmaEmpiricalBayes.Family.SEPARATE;
                case "global" -> LimmaEmpiricalBayes.Family.GLOBAL;
                case "hierarchical" -> LimmaEmpiricalBayes.Family.HIERARCHICAL;
                default -> throw new IOException("Choose separate, global or hierarchical");
            };
            double alpha = number(opts.getOrDefault("alpha","0.05"),"alpha");
            double lfc = number(opts.getOrDefault("lfc","0"),"lfc");
            var r = LimmaEmpiricalBayes.decide(p.values(),b.values(),family,alpha,lfc);
            if (lfc > 0) warnings.add("The absolute effect filter is applied after inference. "
                    + "Use fit --test treat for a threshold null hypothesis.");
            if (r.screen() != null) warnings.add("Read screen_bh and cutoff. The adjusted values apply within selected "
                    + "features. Unselected rows have adjusted values set to one.");
            try (var table = output(dir,"decisions.tsv","feature","test","estimate","p","screen_bh","adjusted","cutoff","call")) {
                for (int i = 0; i < p.ids().size(); i++)
                    for (int j = 0; j < p.columns().size(); j++)
                        table.printRecord(p.ids().get(i),p.columns().get(j),b.values()[i][j],p.values()[i][j],
                                r.screen() == null ? "NA" : r.screen()[i],r.adjusted()[i][j],r.cutoff(),r.calls()[i][j]);
            }
            checkInputs(Map.of("p-values",source,"effects",effects), manifest);
            manifest.put("adjustment","Benjamini-Hochberg");
            manifest.put("family",family.name().toLowerCase(Locale.ROOT));
            manifest.put("alpha",alpha);
            manifest.put("lfc",lfc);
            manifest.put("cutoff",r.cutoff());
        });
    }
}
