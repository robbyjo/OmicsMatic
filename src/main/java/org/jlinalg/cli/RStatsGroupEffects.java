/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.inference.AssociationStatistics;
import org.jlinalg.inference.DegreesOfFreedomMethod;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Inference for disjoint Gaussian means or their supplied no-intercept coefficient summaries. */
final class RStatsGroupEffects {
    private RStatsGroupEffects() {}

    static final Set<String> OPTIONS = Set.of("input","out","reference","heatmap");
    static final String HELP = """
            r-stats group-summary --input TABLE --reference t|normal --out NEW
              Supply stratum, group, n, estimate and se for each disjoint group mean.
              t assumes residual df = total n minus number of groups within the stratum.
              Recomputes two-sided coefficient tests against zero, not an omnibus comparison.
              Add --heatmap true for signed -log10(p) in heatmap.tsv and heatmap.svg.
              Read effects.tsv and WARNINGS.md. See docs/literature/group-effects.md.
            """;

    static VariantScoreAnalysis.TableWriter table(Path out, String filename) throws IOException {
        return VariantScoreAnalysis.output(out,filename,"stratum","group","n","estimate","standard_error",
                "reference","df","statistic","p_value","neg_log10_p","lower_95","upper_95","status");
    }

    static boolean write(VariantScoreAnalysis.TableWriter table, String stratum, String group, long n, double estimate, double se,
                         boolean normal, long df, RStatsGroupHeatmap map) throws IOException {
        String reference = normal ? "normal" : "t";
        Object degrees = normal ? "NA" : df;
        if (!normal && df<=0 || !(se>0 && Double.isFinite(se))) {
            table.printRecord(stratum,group,n,estimate,Double.isFinite(se) ? se : "NA",reference,degrees,
                    "NA","NA","NA","NA","NA",!normal && df<=0 ? "no_residual_df" : "invalid_standard_error");
            if (map!=null) map.add(stratum,group,Double.NaN);
            return false;
        }
        double[] values = {estimate}, errors = {se};
        var tests = normal ? AssociationStatistics.normal(values,errors)
                : AssociationStatistics.studentT(values,errors,df,DegreesOfFreedomMethod.RESIDUAL);
        double critical = normal ? jdistlib.Normal.quantile(.975,0,1,true,false)
                : jdistlib.T.quantile(.975,df,true,false);
        double stat = tests.statistics()[0], p = tests.pValues()[0], logP = tests.negativeLog10PValues()[0];
        double lower = estimate-critical*se, upper = estimate+critical*se;
        if (!Double.isFinite(lower) || !Double.isFinite(upper) || !Double.isFinite(stat)
                || !Double.isFinite(p) || !Double.isFinite(logP))
            throw new IOException("Coefficient inference exceeds numerical range. Check estimate and SE scales");
        table.printRecord(stratum,group,n,estimate,se,reference,degrees,stat,p,logP,lower,upper,"tested");
        if (map!=null) map.add(stratum,group,Math.signum(estimate)*logP);
        return true;
    }

    private record Row(int n, double estimate, double se) {}

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        String reference = FollowupSupport.required(opts,"reference");
        if (!Set.of("normal","t").contains(reference)) throw new IOException("Use --reference t or normal");
        boolean normal = reference.equals("normal");
        var input = input(opts,"input");
        var data = new LinkedHashMap<String,Map<String,Row>>();
        try (var parser = open(input.path(),"stratum","group","n","estimate","se")) {
            for (var record : parser) {
                String stratum = field(record,"stratum"), group = field(record,"group");
                if (stratum.equals("NA") || group.equals("NA"))
                    throw new IOException("Missing group or stratum on record "+record.getRecordNumber());
                var groups = data.computeIfAbsent(stratum,k -> new LinkedHashMap<>());
                var row = new Row(positive(field(record,"n"),"n"),number(field(record,"estimate"),"estimate"),
                        number(field(record,"se"),"se"));
                if (row.se()<=0) throw new IOException("Use positive standard errors on record "+record.getRecordNumber());
                if (groups.putIfAbsent(group,row)!=null)
                    throw new IOException("Duplicate group within a stratum on record "+record.getRecordNumber());
            }
        }
        input.check();
        if (data.isEmpty()) throw new IOException("Supply a row for each disjoint group");
        var map = FollowupSupport.bool(opts,"heatmap",false) ? new RStatsGroupHeatmap() : null;
        int skipped = 0;
        try (var table = table(out,"effects.tsv")) {
            for (var stratum : data.entrySet()) {
                var groups = stratum.getValue();
                long df = groups.values().stream().mapToLong(Row::n).sum()-groups.size();
                for (var entry : groups.entrySet()) {
                    Row r = entry.getValue();
                    if (!write(table,stratum.getKey(),entry.getKey(),r.n(),r.estimate(),r.se(),normal,df,map)) skipped++;
                }
            }
        }
        if (map!=null) map.write(out);
        warnings.add("Summary tests use the supplied estimates and standard errors. Verify group membership and precision."
                + (normal ? " The reference is standard normal." :
                " The t reference assumes disjoint groups with no other predictors and residual df equal to total n minus group count."));
        if (skipped>0) warnings.add("No residual degrees of freedom for "+skipped+
                " coefficient tests. Check sample counts before interpreting effects.tsv.");
        manifest.put("input_sha256_group_summary",input.sha256());
        manifest.put("reference",reference);
    }
}
