/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;

/** Nested Gaussian models with an intercept or a separate mean for each observed group. */
final class RStatsGroupAnova {
    private RStatsGroupAnova() {}
    static final Set<String> OPTIONS = Set.of("input","response","group","strata","weight","se","effects","heatmap","test","dispersion","out");
    static final String HELP = """
            r-stats group-anova --input TABLE --response VALUE --group CLUSTER [--strata AXIS] --out NEW
              Fits a common mean and separate group means using the same complete observations.
              Use --weight COLUMN for Gaussian prior weights. Zero-weight rows are counted and omitted.
              Or use --se COLUMN for inverse-variance weights from positive standard errors.
              --effects true adds coefficient tests and 95% intervals in effects.tsv and pooled.tsv.
              Add --heatmap true with --effects true for signed -log10(p) values by group.
              Default: --test F. Use --test Chisq for a dispersion-scaled deviance test.
              Chisq uses the fitted residual dispersion unless --dispersion specifies a positive fixed value.
              anova.tsv contains the nested comparisons. groups.tsv contains fitted means and standard errors.
            """;

    private static final class Stratum {
        final RStatsGroupModel model = new RStatsGroupModel();
        final RStatsGroupModel pooled = new RStatsGroupModel();
        long input, missing, zero;
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String response = FollowupSupport.required(opts,"response");
        String group = FollowupSupport.required(opts,"group");
        String strata = opts.get("strata"), weight = opts.get("weight");
        String se = opts.get("se");
        if (se!=null && weight!=null) throw new IOException("Choose either --se or --weight");
        boolean effects = FollowupSupport.bool(opts,"effects",false);
        var map = FollowupSupport.bool(opts,"heatmap",false) ? new RStatsGroupHeatmap() : null;
        if (map!=null && !effects) throw new IOException("Use --effects true with --heatmap true");
        String precision = se==null ? weight : se;
        String test = opts.getOrDefault("test","F");
        if (!Set.of("F","Chisq").contains(test)) throw new IOException("Choose --test F or Chisq");
        Double fixed = null;
        if (opts.containsKey("dispersion")) {
            fixed = AnalysisFileSupport.number(opts.get("dispersion"),"dispersion");
            if (!test.equals("Chisq") || fixed<=0)
                throw new IOException("A positive fixed --dispersion requires --test Chisq");
        }
        var columns = new ArrayList<>(List.of(response,group));
        if (strata!=null) columns.add(strata);
        if (precision!=null) columns.add(precision);
        var input = AnalysisFileSupport.input(opts,"input");
        var batches = new LinkedHashMap<String,Stratum>();
        long noStratum = 0;
        try (var table = AnalysisFileSupport.open(input.path(),columns.toArray(String[]::new))) {
            for (CSVRecord row : table) {
                if (!row.isConsistent()) throw new IOException("Unexpected field count on input record " + row.getRecordNumber());
                String label = strata==null ? "all" : row.get(strata);
                if (missingLabel(label)) { noStratum++; continue; }
                Stratum batch = batches.computeIfAbsent(label, ignored -> new Stratum());
                batch.input++;
                String level = row.get(group), raw = row.get(response), rawWeight = precision==null ? "1" : row.get(precision);
                if (missingLabel(level) || missingNumber(raw) || missingNumber(rawWeight)) { batch.missing++; continue; }
                double w = AnalysisFileSupport.number(rawWeight,(se==null ? "weight" : "SE")+" on input record "+row.getRecordNumber());
                if (se!=null) {
                    if (w<=0) throw new IOException("Expected positive SE on input record "+row.getRecordNumber());
                    w = (1.0/w)/w;
                    if (!Double.isFinite(w) || w<=0) throw new IOException("Unusable inverse variance on input record "+row.getRecordNumber());
                }
                double y = AnalysisFileSupport.number(raw,"response on input record " + row.getRecordNumber());
                if (w<0) throw new IOException("Negative weight on input record " + row.getRecordNumber());
                if (w==0) { batch.zero++; continue; }
                batch.model.add(level,y,w);
                if (effects) batch.pooled.add("all",y,w);
            }
        }
        input.check();
        if (batches.isEmpty()) throw new IOException("No rows with a usable stratum. Supply at least one group comparison");
        int undefined = 0, invalidEffects = 0;
        long omitted = 0, zero = 0;
        try (var results = VariantScoreAnalysis.output(out,"anova.tsv","stratum","input_rows","missing_rows",
                     "zero_weight_rows","n","groups","null_deviance","residual_deviance","deviance_difference",
                     "df_test","df_residual","dispersion","test","statistic","p_value","status");
             var groups = VariantScoreAnalysis.output(out,"groups.tsv","stratum","group","n","sum_weights",
                     "mean","standard_error");
             var coefficients = effects ? RStatsGroupEffects.table(out,"effects.tsv") : null;
             var pooled = effects ? RStatsGroupEffects.table(out,"pooled.tsv") : null) {
            for (var entry : batches.entrySet()) {
                Stratum batch = entry.getValue();
                var fit = batch.model.fit(test,fixed);
                String status = "tested";
                if (Double.isNaN(fit.pValue())) {
                    status = fit.n()==0 ? "no_complete_cases" : fit.groups()<2 ? "fewer_than_two_groups" :
                            fit.dfResidual()==0 ? "no_residual_df" : "undefined_test";
                    undefined++;
                }
                results.printRecord(entry.getKey(),batch.input,batch.missing,batch.zero,fit.n(),fit.groups(),
                        cell(fit.nullDeviance()),cell(fit.residualDeviance()),cell(fit.devianceDifference()),
                        fit.dfTest(),fit.dfResidual(),cell(fit.dispersion()),test,cell(fit.statistic()),cell(fit.pValue()),status);
                for (var g : fit.estimates())
                    groups.printRecord(entry.getKey(),g.name(),g.n(),g.sumWeights(),cell(g.mean()),cell(g.standardError()));
                if (effects) {
                    for (var g : fit.estimates())
                        if (!RStatsGroupEffects.write(coefficients,entry.getKey(),g.name(),g.n(),g.mean(),
                                g.standardError(),fixed!=null,fit.dfResidual(),map)) invalidEffects++;
                    var common = batch.pooled.fit(test,fixed);
                    for (var g : common.estimates())
                        if (!RStatsGroupEffects.write(pooled,entry.getKey(),"all",g.n(),g.mean(),
                                g.standardError(),fixed!=null,common.dfResidual(),null)) invalidEffects++;
                }
                omitted += batch.missing;
                zero += batch.zero;
            }
        }
        if (noStratum+omitted>0) warnings.add("Rows excluded for missing strata (" + noStratum +
                ") or missing responses, groups or weights (" + omitted + "). Check anova.tsv and the input identifiers.");
        if (zero>0) warnings.add("Excluded " + zero + " rows with zero prior weight. See zero_weight_rows in anova.tsv.");
        if (undefined>0) warnings.add("The requested test was undefined in " + undefined +
                " strata. Check the status, group count, residual degrees of freedom and variation in anova.tsv.");
        if (map!=null) map.write(out);
        if (invalidEffects>0) warnings.add("Withheld "+invalidEffects+
                " coefficient tests. Check residual degrees of freedom and variation in effects.tsv and pooled.tsv.");
        if (se!=null) manifest.put("inverse_variance_se_column",se);
        if (effects) manifest.put("coefficient_reference",fixed==null ? "t" : "normal");
        manifest.put("input_sha256_group_anova",input.sha256());
        manifest.put("dispersion_source",fixed==null ? "residual mean square" : "user supplied");
        manifest.put("missing_strata_rows",noStratum);
    }

    private static boolean missingLabel(String s) { return s.isBlank() || s.equals("NA"); }
    private static boolean missingNumber(String s) { return missingLabel(s) || s.equals("NaN"); }
    private static String cell(double v) {
        if (Double.isNaN(v)) return "NA";
        return Double.isInfinite(v) ? (v<0 ? "-Inf" : "Inf") : Double.toString(v);
    }
}
