/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import com.google.gson.GsonBuilder;
import org.apache.commons.math3.distribution.TDistribution;
import org.jlinalg.glm.GlmFamilies;
import org.jlinalg.glmm.GlmmQuadrature;

final class Lme4Native {
    private Lme4Native() {}
    record Fit(double[] beta,double[] standardError,double[] intercepts,double[] fitted,
               double groupVariance,double residualVariance,double logLikelihood,boolean singular,
               double[] df,String method) {}

    static void run(Map<String,String> opts,Path input,Path out,Map<String,Object> manifest,List<String> warnings,boolean forest) throws IOException {
        String family=forest ? opts.getOrDefault("family","gaussian") : FollowupSupport.required(opts,"family");
        if(!Set.of("gaussian","binomial").contains(family)) throw new IOException("Choose gaussian or binomial for --family");
        boolean gaussian=family.equals("gaussian");
        String dfMethod=opts.getOrDefault("df-method",forest?"satterthwaite":"none");
        String intervalMethod=opts.getOrDefault("interval-method",forest?"residual-t":"none");
        if(opts.containsKey("interval-method") && !Set.of("residual-t","satterthwaite").contains(intervalMethod))
            throw new IOException("--interval-method must be residual-t or satterthwaite");
        if(opts.containsKey("conf-level") && intervalMethod.equals("none"))
            throw new IOException("Choose --interval-method residual-t or satterthwaite with --conf-level");
        if(!gaussian && (!intervalMethod.equals("none") || forest))
            throw new IOException("Fixed-effect t intervals and plot-model require --family gaussian");
        if(forest && !dfMethod.equals("satterthwaite"))
            throw new IOException("plot-model uses --df-method satterthwaite to label its coefficient tests");
        double level=Lme4ConfidenceIntervals.level(opts);
        if(!Set.of("satterthwaite","none").contains(dfMethod) || (!gaussian && !dfMethod.equals("none")))
            throw new IOException("Satterthwaite degrees of freedom require a Gaussian model");
        if(!gaussian && opts.containsKey("reml")) throw new IOException("REML is available for Gaussian models");
        if(gaussian && opts.containsKey("n-agq")) throw new IOException("Set --n-agq only for a binomial model");
        String remlSetting=opts.getOrDefault("reml","true");
        if(!Set.of("false","true").contains(remlSetting)) throw new IOException("Use true or false for --reml");
        String formula=FollowupSupport.required(opts,"formula");
        var data=Lme4Data.read(input,formula,family,opts.get("weights"));
        var runtime=new LinkedHashMap<String,Object>();
        runtime.put("operation",forest?"plot-model":"fit");runtime.put("family",family);runtime.put("formula",formula);
        runtime.put("n_input",data.inputRows());runtime.put("nobs",data.y().length);
        runtime.put("input_sha256",manifest.get("input_sha256"));runtime.put("df_method",dfMethod);
        if(data.inputRows()!=data.y().length) warnings.add("Omitted "+(data.inputRows()-data.y().length)+" incomplete model rows. fitted.tsv uses original data row numbers.");
        Fit fit;
        if(gaussian){
            boolean reml=Boolean.parseBoolean(remlSetting);
            fit=Lme4Gaussian.fit(data,reml,dfMethod.equals("satterthwaite") || intervalMethod.equals("satterthwaite"),warnings);
            runtime.put("reml",reml);
        } else {
            int nodes=FollowupSupport.integer(opts,"n-agq",1,1,512);
            var conditional=GlmmQuadrature.fitFixedOrder(data.y(),data.x(),data.groups(),GlmFamilies.binomial(),
                    data.weight(),data.offset(),nodes);
            var result=conditional.fit();
            if(!result.converged()) throw new IOException("Binomial fit did not converge: "+result.status()+". Inspect separation, predictor scaling and group sizes.");
            double[] beta=result.fixedEffects(),intercepts=conditional.conditionalIntercepts(),fitted=new double[data.y().length];
            for(int i=0;i<fitted.length;i++){
                double eta=data.offset()[i]+intercepts[i];
                for(int j=0;j<beta.length;j++) eta+=data.x()[i][j]*beta[j];
                fitted[i]=eta>=0 ? 1/(1+Math.exp(-eta)) : Math.exp(eta)/(1+Math.exp(eta));
            }
            // For multiple Hermite nodes, lme4 reports a likelihood relative to the saturated binomial.
            double full=result.logLikelihood()+(data.saturatedOriginal()-data.saturatedEffective());
            double reported=nodes==1 ? full : result.logLikelihood()-data.saturatedEffective();
            runtime.put("full_log_likelihood",full);
            runtime.put("saturated_log_likelihood",data.saturatedOriginal());
            runtime.put("log_likelihood_scale",nodes==1 ? "full binomial" : "relative to saturated binomial");
            fit=new Fit(beta,result.standardErrors(),intercepts,fitted,result.randomVariance(),Double.NaN,
                    reported,result.randomStandardDeviation()<1e-4,null,nodes==1?"Laplace":"adaptive Gauss-Hermite");
            runtime.put("n_agq",nodes);runtime.put("gradient_norm",result.gradientNorm());runtime.put("evaluations",result.evaluations());
        }
        if(fit.singular) warnings.add("Singular random-intercept fit at the 1e-4 standard-deviation threshold. Inspect the variance-components table.");
        var levels=new TreeMap<String,Double>();
        for(int i=0;i<data.y().length;i++) levels.put(data.groups().get(i),fit.intercepts[i]);
        try(var fixed=VariantScoreAnalysis.output(out,"fixed-effects.tsv","term","estimate","std_error","statistic");
            var random=VariantScoreAnalysis.output(out,"random-effects.tsv","group","level","term","estimate");
            var variance=VariantScoreAnalysis.output(out,"variance-components.tsv","group","term1","term2","variance_covariance","sd_correlation");
            var fitted=VariantScoreAnalysis.output(out,"fitted.tsv","row","fitted","residual")){
            for(int j=0;j<fit.beta.length;j++) fixed.printRecord(data.terms().get(j),fit.beta[j],fit.standardError[j],fit.beta[j]/fit.standardError[j]);
            for(var entry:levels.entrySet()) random.printRecord(data.grouping(),entry.getKey(),"(Intercept)",entry.getValue());
            variance.printRecord(data.grouping(),"(Intercept)","NA",fit.groupVariance,Math.sqrt(fit.groupVariance));
            if(gaussian) variance.printRecord("Residual","NA","NA",fit.residualVariance,Math.sqrt(fit.residualVariance));
            for(int i=0;i<data.y().length;i++) fitted.printRecord(data.rowNumbers()[i],fit.fitted[i],data.y()[i]-fit.fitted[i]);
        }
        if(dfMethod.equals("satterthwaite")) try(var inference=VariantScoreAnalysis.output(out,"inference.tsv","term","df","p_value")){
            for(int j=0;j<fit.beta.length;j++){
                if(!(fit.df[j]>0) || !Double.isFinite(fit.df[j])) throw new IOException("Undefined denominator degrees of freedom for "+data.terms().get(j));
                double t=fit.beta[j]/fit.standardError[j];
                inference.printRecord(data.terms().get(j),fit.df[j],2*new TDistribution(fit.df[j]).cumulativeProbability(-Math.abs(t)));
            }
        }
        if(!intervalMethod.equals("none")) {
            var intervals=Lme4ConfidenceIntervals.write(out,data.terms(),data.y().length,fit,intervalMethod,level);
            runtime.put("interval_method",intervalMethod);
            runtime.put("conf_level",level);
            if(forest) Lme4ForestPlot.write(out,intervals,fit.df,opts.get("terms"),level);
        }
        runtime.put("method",fit.method);runtime.put("singular",fit.singular);runtime.put("converged",true);
        runtime.put("log_likelihood",fit.logLikelihood);runtime.put("fixed_terms",fit.beta.length);runtime.put("random_terms",levels.size());
        runtime.put("warnings",List.copyOf(warnings));manifest.putAll(runtime);
        Files.writeString(out.resolve("runtime.json"),new GsonBuilder().setPrettyPrinting().create().toJson(runtime)+"\n");
    }
}
