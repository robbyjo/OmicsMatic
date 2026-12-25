/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import jdistlib.Normal;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.GctaFixedContrast.*;

/** R023 prediction on the supplied coefficient scale. No implicit choice of phenotype or link. */
final class FamilyPrediction {
    private FamilyPrediction() {}

    record Profile(double size,double lambda) {
        Profile {
            if (!Double.isFinite(size) || size<1 || !Double.isFinite(lambda) || lambda<0)
                throw new IllegalArgumentException("Require mean_size >= 1 and nonnegative finite lambda");
        }
        double factor() { return (1 + lambda/size)/(1 + lambda); }
    }

    static Profile fit(Path path, Map<String,Object> meta,List<String> warnings) throws IOException {
        var sizes=new LinkedHashMap<String,Integer>();
        boolean differing=false;
        try (var parser=open(path,"Fam_ID","n_sib","ANC1")) {
            for (var r:parser) {
                String id=label(r,"Fam_ID");
                String declared=r.get("n_sib");
                int n=declared.isEmpty() || declared.equals("NA") || declared.equals("NaN") ?
                        0 : positive(declared,"n_sib");
                if (sizes.putIfAbsent(id,n)!=null && sizes.get(id)!=n) differing=true;
            }
        }
        if (differing) warnings.add("Inconsistent n_sib in a family. As in R023, the first declaration per Fam_ID is used. Check row order.");
        if (sizes.containsValue(0)) warnings.add("Missing first n_sib omitted from the family-size mean. Check the family population.");
        double size=sizes.values().stream().filter(n->n>0).mapToInt(n->n).average().orElseThrow(
                ()->new IOException("No family sizes"));
        var data=Lme4Data.read(path,"ANC1 ~ 1 + (1 | Fam_ID)","gaussian",null);
        var fit=Lme4Gaussian.fit(data,true,false,warnings);
        if (!(fit.groupVariance()>0) || !(fit.residualVariance()>0) || fit.singular())
            throw new IOException("No reliable positive family variance. Check the random-intercept fit");
        if (data.y().length!=data.inputRows())
            warnings.add("The random-intercept fit omits incomplete observations. Mean family size counts all declared families.");
        Map<String,Long> counts=new HashMap<>();
        data.groups().forEach(id->counts.merge(id,1L,Long::sum));
        if (sizes.entrySet().stream().anyMatch(e->counts.getOrDefault(e.getKey(),0L).longValue()!=e.getValue()))
            warnings.add("One or more declared sibship sizes differ from the number of fitted rows. Confirm the family-size population.");
        meta.put("family_count",sizes.size());
        meta.put("family_size_count",sizes.values().stream().filter(n->n>0).count());
        meta.put("profile_nobs",data.y().length);
        meta.put("family_variance",fit.groupVariance());
        meta.put("residual_variance",fit.residualVariance());
        return new Profile(size,fit.residualVariance()/fit.groupVariance());
    }

    static void points(Path input,Profile profile,Path dir,List<String> warnings) throws IOException {
        var ids=new HashSet<String>();
        warnings.add("Point estimates only. Supply both SEs and covariance with --format family for uncertainty. "
                + "Use individual and family-mean coefficients on one scale.");
        try (var table=open(input,"id");
             var w=output(dir,"results.tsv","id","mean_size","lambda","c","estimate")) {
            var keys=new HashSet<>(List.of("id","beta_within","beta_between"));
            if (profile==null) keys.addAll(List.of("mean_size","lambda"));
            requireColumns(table,keys);
            for (CSVRecord row:table) {
                String id=label(row,"id");
                if (!ids.add(id)) throw new IOException("Duplicate prediction id "+id);
                Profile p=profile==null ? new Profile(value(row,"mean_size"),value(row,"lambda")) : profile;
                double estimate=Math.fma(p.factor(),value(row,"beta_between"),value(row,"beta_within"));
                if (!Double.isFinite(estimate)) throw new IOException("Invalid estimate for "+id);
                w.printRecord(id,p.size(),p.lambda(),p.factor(),estimate);
            }
        }
        if (ids.isEmpty()) throw new IOException("No predictions supplied");
    }

    static void run(Path input,GctaFixedModel model,Profile profile,Path dir,List<String> warnings)
            throws IOException {
        var ids=new HashSet<String>();
        warnings.add("Prediction assumes individual and family-mean coefficients in the original parameterization. "
                + "Use one scale and a separate family variance model. Uncertainty in mean_size and lambda is not propagated.");
        try (var table=open(input,"id");
             var w=output(dir,"results.tsv","id","mean_size","lambda","c","estimate","se","variance",
                     "observed","se_observed","difference","se_difference","p_difference",
                     "beta_within","se_within","beta_between","se_between","covariance","cross_term")) {
            var keys=new HashSet<>(List.of("id"));
            if (profile==null) keys.addAll(List.of("mean_size","lambda"));
            if (model==null) keys.addAll(List.of("beta_within","se_within","beta_between","se_between","covariance"));
            else keys.addAll(List.of("within","between"));
            boolean observed=table.getHeaderNames().contains("observed");
            if (observed) {
                keys.addAll(List.of("observed","se_observed"));
                warnings.add("The prediction minus observation test assumes independent samples. "
                        + "Do not interpret se_difference or p_difference for overlapping samples.");
            }
            requireColumns(table,keys);
            for (CSVRecord row:table) {
                String id=label(row,"id");
                if (!ids.add(id)) throw new IOException("Duplicate prediction id " + id);
                Profile p=profile==null ? new Profile(value(row,"mean_size"),value(row,"lambda")) : profile;
                double a,b,x,y,cov;
                if (model==null) {
                    a=value(row,"beta_within"); b=value(row,"beta_between");
                    x=value(row,"se_within"); y=value(row,"se_between"); cov=value(row,"covariance");
                } else {
                    int i=model.index(label(row,"within")), j=model.index(label(row,"between"));
                    if (i==j) throw new IOException("Supply distinct within and between terms");
                    a=model.beta()[i]; b=model.beta()[j]; x=model.se()[i]; y=model.se()[j];
                    cov=model.covariance()[i][j];
                }
                if (!(x>0 && y>0) || Math.abs(cov)>x*y)
                    throw new IOException("Check positive standard errors and covariance bound for "+id);
                double c=p.factor(), estimate=Math.fma(c,b,a);
                // Stable for strong negative correlation. Equivalent to x² + c²y² + 2c cov.
                double cross=2*c*cov, diff=x-c*y;
                double variance=diff*diff + 2*c*(x*y+cov);
                if (!(variance>0) || !Double.isFinite(variance) || !Double.isFinite(estimate))
                    throw new IOException("Nonpositive or non-finite prediction variance or estimate for "+id+". Check precision");
                double se=Math.sqrt(variance);
                if (variance<1e-6*(x*x+c*c*y*y))
                    warnings.add("Severe cancellation in "+id+". Review the original unrounded covariance and SEs.");
                Object v="NA",s="NA",d="NA",sd="NA",prob="NA";
                if (observed) {
                    double o=value(row,"observed"), so=value(row,"se_observed");
                    double difference=estimate-o, error=Math.hypot(se,so);
                    if (!(so>0) || !Double.isFinite(error) || !Double.isFinite(difference))
                        throw new IOException("Check the observed effect and its positive standard error for "+id);
                    v=o; s=so; d=difference; sd=error;
                    prob=2*Normal.cumulative(Math.abs(difference/error),0,1,false,false);
                }
                w.printRecord(id,p.size(),p.lambda(),c,estimate,se,variance,v,s,d,sd,prob,a,x,b,y,cov,cross);
            }
        }
        if (ids.isEmpty()) throw new IOException("No predictions supplied");
    }
}
