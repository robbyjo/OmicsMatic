/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;
import static org.jlinalg.cli.LineModels.*;

/** Two-dimensional probabilistic line classification, including the Fu et al. XCI analysis. */
final class LineModelsCli {
    private LineModelsCli() {}

    private static final String HELP="""
            linemodels fit --input FILE --models FILE --out NEW [--error-correlation R]
                           [--scales fixed|shared|separate|two-stage] [--max-iterations N]
            linemodels r051 --input FILE --out NEW [--training all|ukb] [--max-iterations N]
            fit takes TSV columns TRAIT X X_SE Y Y_SE and models MODEL SCALE SLOPE COR PRIOR.
            Scales default to fixed. Training estimates mixture weights, then classification
            returns to the supplied prior. Inspect FITTED_PROBABILITY for the fitted alternative.
            r051 takes TRAIT FEMALE FEMALE_SE MALE MALE_SE REGION. Give both X and autosome
            rows in fractions. Prefix FinnGen IDs with FinnGen: for UKB-only training.
            The article and Table S9 report different trait counts. See docs/literature/linemodels.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            var allowed=new HashSet<>(Set.of("input","out","max-iterations"));
            switch (op) {
                case "fit" -> allowed.addAll(List.of("models","scales","error-correlation"));
                case "r051" -> allowed.add("training");
                default -> throw new IllegalArgumentException("Choose fit or r051");
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return execute("linemodels",op,opts,out,err,(dir,m,w)->analyze(op,opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See linemodels --help.");
            return 2;
        }
    }

    private static List<Model> models(Pin pin) throws IOException {
        var models=new ArrayList<Model>();
        try (var file=open(pin.path(),"MODEL","SCALE","SLOPE","COR","PRIOR")) {
            for (var r:file) {
                String key=field(r,"SLOPE");
                double slope=switch(key) {
                    case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
                    case "-Inf" -> Double.NEGATIVE_INFINITY;
                    default -> number(key,"SLOPE");
                };
                models.add(new Model(field(r,"MODEL"),number(field(r,"SCALE"),"SCALE"),slope,
                        number(field(r,"COR"),"COR"),number(field(r,"PRIOR"),"PRIOR")));
            }
        }
        pin.check();
        if (models.isEmpty()) throw new Unavailable("Supply a populated line model table");
        return models;
    }

    private static Map<String,List<Observation>> observations(Pin pin,boolean study) throws IOException {
        var groups=new LinkedHashMap<String,List<Observation>>();
        var ids=new HashMap<String,Set<String>>();
        String x=study?"FEMALE":"X",y=study?"MALE":"Y";
        var fields=new ArrayList<>(List.of("TRAIT",x,x+"_SE",y,y+"_SE"));
        if (study) fields.add("REGION");
        try (var file=open(pin.path(),fields.toArray(String[]::new))) {
            for (var r:file) {
                String id=field(r,"TRAIT"),region=study?field(r,"REGION"):"custom";
                if (study && !Set.of("X","autosome").contains(region))
                    throw new IOException("Set REGION to X or autosome for "+id);
                if (!ids.computeIfAbsent(region,s->new HashSet<>()).add(id))
                    throw new IOException("Duplicate trait "+id+" in "+region+". Use cohort-specific IDs");
                double a=number(field(r,x),x),b=number(field(r,y),y);
                double sx=number(field(r,x+"_SE"),x+"_SE"),sy=number(field(r,y+"_SE"),y+"_SE");
                if (sx<=0 || sy<=0) throw new IOException("Use positive standard errors for "+id);
                if (study && (a<0 || b<0 || a>1 || b>1))
                    throw new IOException("For R051 supply heritability fractions in [0,1] for "+id);
                groups.computeIfAbsent(region,s->new ArrayList<>()).add(new Observation(id,a,sx,b,sy));
            }
        }
        pin.check();
        if (groups.isEmpty()) throw new Unavailable("No observations. Supply a populated input table");
        if (study && (groups.size()!=2 || !ids.get("X").equals(ids.get("autosome"))))
            throw new IOException("Use the same cohort-specific TRAIT identifiers in X and autosome");
        return groups;
    }

    static String group(String best,double p) { return p>.80?best:"uncategorized"; }

    private static void analyze(String op,Map<String,String> opts,Path dir,Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        boolean study=op.equals("r051");
        boolean ukb=switch(opts.getOrDefault("training","all")) {
            case "all" -> false;
            case "ukb" -> true;
            default -> throw new IOException("Set --training to all or ukb");
        };
        String mode=study?"two-stage":opts.getOrDefault("scales","fixed");
        double corr=number(opts.getOrDefault("error-correlation","0"),"--error-correlation");
        int limit=positive(opts.getOrDefault("max-iterations","10000"),"--max-iterations");
        Pin input=input(opts,"input"),modelFile=study?null:input(opts,"models");
        manifest.put("observations_sha256",input.sha256());
        manifest.put("scale_mode",mode);
        if (modelFile!=null) manifest.put("models_sha256",modelFile.sha256());
        List<Model> custom=study?List.of():models(modelFile);
        var data=observations(input,study);
        if (study) {
            int n=data.get("X").size(),train=training(data.get("X"),ukb).length;
            warnings.add("R051 sensitivity analysis. The methods report 34 traits. Table S9 has 35 UKB and three FinnGen "
                    +"entries per region. Training on "+train+" and scoring "+n+" per region. Verify the training set, "
                    +"input precision and units before comparing with published assignments.");
            warnings.add("Report PROBABILITY under equal priors. FITTED_PROBABILITY uses the estimated proportions. "
                    +"These trait-level models do not identify individual loci escaping X inactivation.");
        }
        try (var params=output(dir,"parameters.tsv","REGION","STAGE","MODEL","SLOPE","COR","SCALE","WEIGHT","LOGLIK");
             var post=output(dir,"posterior.tsv","REGION","TRAIT","MODEL","PRIOR","PROBABILITY","FITTED_PROBABILITY");
             var calls=output(dir,"classification.tsv","REGION","TRAIT","BEST","PROBABILITY","GROUP");
             var diag=output(dir,"diagnostics.tsv","REGION","STAGE","TRAINED","SCORED","ITERATIONS","STOP","ERROR_COR")) {
            for (var entry:data.entrySet()) {
                String region=entry.getKey();
                var rows=entry.getValue();
                var specs=study?studyModels(rows,ukb,region.equals("X")):custom;
                Result result=fit(rows,specs,mode,ukb,corr,limit,warnings);
                int trained=training(rows,ukb).length;
                for (var stage:result.steps()) {
                    diag.printRecord(region,stage.name(),trained,rows.size(),stage.iterations(),stage.reason(),corr);
                    for (int k=0;k<specs.size();k++) {
                        var m=specs.get(k);
                        params.printRecord(region,stage.name(),m.name(),m.slope(),m.cor(),stage.scales()[k],
                                stage.weights()[k],stage.likelihood());
                    }
                }
                for (int i=0;i<rows.size();i++) {
                    String id=rows.get(i).trait();
                    double[] p=result.posterior()[i];
                    int best=0;
                    for (int k=0;k<p.length;k++) {
                        post.printRecord(region,id,specs.get(k).name(),result.priors()[k],p[k],result.fitted()[i][k]);
                        if (p[k]>p[best]) best=k;
                    }
                    String name=specs.get(best).name();
                    calls.printRecord(region,id,name,p[best],group(name,p[best]));
                }
            }
        }
        input.check();
        if (modelFile!=null) modelFile.check();
    }
}
