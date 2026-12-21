/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Quantile-specific polygenic score effects, paired bootstrap and correlated trends. */
final class ScoreTrendCli {
    private ScoreTrendCli() {}

    private static final String HELP = """
            score-trend r050 --input individuals.tsv --out NEW
              Adjusts pheno and pgs for age, age squared, sex, age by sex, PC1 to PC10.
            score-trend fit --input individuals.tsv [--covariates CSV] --out NEW
              Both fit 19 conditional quantiles on standardized residuals. Options:
              [--replicates 1000] [--m COUNT] [--seed 1] or [--draws one-based.tsv]
              [--scaling paper|zenodo] [--lambda 1.05,1.1,1.2,1.5,2]
              Default m is min(n,10000). Read WARNINGS.md before interpreting ratios.
            score-trend gls --input effects.tsv --covariance covariance.tsv --out NEW
              Use joint sampling covariance, with labels in effect order on both axes.
              See docs/literature/scoretrend.md for assumptions and validation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var keys = new HashSet<>(Set.of("input","out"));
            if (op.equals("gls")) keys.add("covariance");
            else if (op.equals("r050") || op.equals("fit")) {
                keys.addAll(List.of("m","seed","replicates","draws","lambda","scaling"));
                if (op.equals("fit")) keys.add("covariates");
            } else throw new IllegalArgumentException("Choose r050, fit or gls");
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return execute("score-trend",op,o,out,err,(dir,manifest,warnings) -> {
                Pin file = input(o,"input");
                manifest.put("input_sha256",file.sha256());
                if (op.equals("gls")) {
                    Pin v = input(o,"covariance");
                    manifest.put("covariance_sha256",v.sha256());
                    trends(dir,ScoreTrendData.gls(file.path(),v.path()));
                    v.check();
                } else {
                    var names = o.containsKey("covariates") ? List.of(o.get("covariates").split(",",-1))
                            : List.<String>of();
                    var data = ScoreTrendData.read(file.path(),op.equals("r050"),names);
                    analyze(data,o,dir,manifest,warnings);
                }
                file.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See score-trend --help.");
            return 2;
        }
    }

    private static void analyze(ScoreTrendData.Data data, Map<String,String> o, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = data.pgs().length;
        int b = FollowupSupport.integer(o,"replicates",1000,20,Integer.MAX_VALUE);
        int m = FollowupSupport.integer(o,"m",Math.min(n,10000),2,n);
        long seed = Long.parseLong(o.getOrDefault("seed","1"));
        String scaling = o.getOrDefault("scaling","paper");
        if (!Set.of("paper","zenodo").contains(scaling)) throw new IOException("Choose --scaling paper or zenodo");
        var bands = new LinkedHashSet<Double>();
        for (String s : o.getOrDefault("lambda","1.05,1.1,1.2,1.5,2").split(",",-1)) {
            double value = number(s,"lambda");
            if (value<=1 || !bands.add(value)) throw new IOException("Use distinct --lambda values above one");
        }
        Pin plan = null;
        int[][] draws = null;
        if (o.containsKey("draws")) {
            if (o.containsKey("seed")) throw new IOException("Omit --seed when using explicit draws");
            plan = input(o,"draws");
            draws = ScoreTrendData.draws(plan.path());
            if (!o.containsKey("replicates")) b = draws.length;
            if (!o.containsKey("m")) m = draws[0].length;
            if (b<20) throw new IOException("Use at least 20 replicates to estimate the 19 by 19 covariance");
            manifest.put("draws_sha256",plan.sha256());
        } else manifest.put("seed",seed);
        manifest.put("n",n);
        manifest.put("omitted",data.omitted());
        manifest.put("adjustment",data.adjustment());
        manifest.put("replicates",b);
        manifest.put("m",m);
        manifest.put("scaling",scaling);
        if (data.omitted()>0) warnings.add("Omitted "+data.omitted()+" rows missing pheno or pgs. "
                +"Draw indices refer to the remaining rows in input order.");
        if (b<1000) warnings.add("Only "+b+" bootstrap samples. Check interval and trend stability with more replicates.");
        if (m<n) warnings.add("Selected "+scaling+" scaling. The R050 paper scales the sampling covariance of ratios. "
                +"The archived qr.boot scales quantile slopes only, leaving OLS unchanged. Compare both settings.");
        var result = ScoreBootstrap.fit(data.pgs(),data.pheno(),b,m,seed,scaling.equals("zenodo"),draws);
        if (plan!=null) plan.check();
        manifest.put("ols_sign_changes",result.signFlips());
        double ols = result.slopes()[0], se = Math.sqrt(result.covariance()[0][0]);
        if (ols<0 || Math.abs(ols)<=1.96*se || result.signFlips()>0)
            warnings.add("Review OLS before using ratios. The paper assumes a positive, significant association. "
                    +"OLS = "+ols+", bootstrap SE = "+se+", bootstrap sign changes = "+result.signFlips()+".");
        if (Arrays.stream(result.ratios()).anyMatch(r -> r<=0))
            warnings.add("A quantile slope is zero or opposes OLS. Do not interpret that ratio as a fold change.");
        writeFits(dir,result,bands);
        double[] tau = new double[19];
        double[][] v = new double[19][];
        for (int i=0; i<19; i++) {
            tau[i] = (i+1)/20.0;
            v[i] = Arrays.copyOfRange(result.covariance()[i+1],1,20);
        }
        trends(dir,ScoreTrend.fit(tau,Arrays.copyOfRange(result.slopes(),1,20),v));
    }

    private static String label(int i) {
        return i==0 ? "OLS" : Double.toString(i/20.0);
    }

    private static void matrix(Path dir, String name, double[][] values, int first) throws IOException {
        var header = new String[values.length+1];
        header[0] = "tau";
        for (int i=0; i<values.length; i++) header[i+1] = label(i+first);
        try (var out = output(dir,name,header)) {
            for (int i=0; i<values.length; i++) {
                var row = new Object[header.length];
                row[0] = header[i+1];
                for (int j=0; j<values.length; j++) row[j+1] = values[i][j];
                out.printRecord(row);
            }
        }
    }

    private static void writeFits(Path dir, ScoreBootstrap.Result fit, Set<Double> bands) throws IOException {
        matrix(dir,"covariance.tsv",fit.covariance(),0);
        matrix(dir,"ratio-covariance.tsv",fit.ratioCovariance(),1);
        try (var out = output(dir,"effects.tsv","tau","slope","se","r2","ratio","ratio_se","lower","upper");
             var tests = output(dir,"bands.tsv","tau","lambda","lower","upper","decision")) {
            int b = fit.ratioDraws().length;
            var ratios = new double[b];
            for (int i=0; i<=19; i++) {
                double slope = fit.slopes()[i], se = Math.sqrt(fit.covariance()[i][i]);
                if (i==0) {
                    out.printRecord("OLS",slope,se,slope*slope,"NA","NA","NA","NA");
                    continue;
                }
                for (int j=0; j<b; j++) ratios[j] = fit.ratioDraws()[j][i-1];
                Arrays.sort(ratios);
                // The archived plot.boots uses these one-based order statistics without interpolation.
                double low = ratios[(int)Math.ceil(.025*b)-1], high = ratios[(int)Math.floor(.975*b)-1];
                out.printRecord(label(i),slope,se,slope*slope,fit.ratios()[i-1],
                        Math.sqrt(fit.ratioCovariance()[i-1][i-1]),low,high);
                for (double k : bands)
                    tests.printRecord(label(i),k,low,high,low>k ? "above" : high<1/k ? "below" : "overlap");
            }
        }
    }

    private static void trends(Path dir, ScoreTrend.Result fits) throws IOException {
        try (var table = output(dir,"trends.tsv","model","term","beta","se","p","loglik","q","qm","qm_p");
             var test = output(dir,"comparison.tsv","lr","df","p")) {
            for (var f : List.of(fits.linear(),fits.quadratic())) {
                for (int i=0; i<f.beta().length; i++)
                    table.printRecord(f.beta().length==2 ? "linear" : "quadratic",
                            i==0 ? "intercept" : i==1 ? "tau" : "tau2",f.beta()[i],f.se()[i],f.p()[i],
                            f.logLikelihood(),f.q(),f.qm(),f.qmP());
            }
            test.printRecord(fits.likelihoodRatio(),1,fits.p());
        }
    }
}
