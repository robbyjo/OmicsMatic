/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** R051 chromosome X mixture. Inputs are effects per SD of genotype in each sex. */
final class LooMixture {
    private LooMixture() {}

    private static final double ALPHA = Math.sqrt(2);
    private static final String[] CLASSES = {"null","female-biased","equal","male-biased"};
    private record Data(List<String> ids, double[][] beta, double[][] se2) {}

    static void analyze(Map<String,String> o, Path dir, Map<String,Object> m, List<String> w,
                        TableWriter points, List<LooAnalysis.Scorer> fits) throws Exception {
        if (o.containsKey("executable")==o.containsKey("draws"))
            throw new IOException("Choose exactly one of --executable or --draws");
        Pin input = input(o,"input");
        Data data = read(input.path());
        input.check();
        m.put("input_sha256",input.sha256());
        m.put("alpha",ALPHA);
        m.put("observations",data.ids.size());
        m.put("class_threshold",0.8);
        var groups = new TreeMap<Integer,List<LooStan.Draw>>();
        if (o.containsKey("draws")) {
            if (o.size()!=3) throw new IOException("Omit sampler options when replaying --draws");
            Pin file = input(o,"draws");
            m.put("draws_sha256",file.sha256());
            draws(file.path(),groups);
            file.check();
            w.add("Replaying draws. Verify matching input, priors, convergence, divergences and energy in the original fit.");
        } else {
            double delta = number(o.getOrDefault("adapt-delta","0.9"),"adapt-delta");
            if (!(delta>0 && delta<1)) throw new IOException("Use --adapt-delta strictly between zero and one");
            m.put("adapt_delta",delta);
            Path program = Path.of(FollowupSupport.required(o,"executable")).toAbsolutePath().normalize();
            if (!java.nio.file.Files.isExecutable(program))
                throw new Unavailable("Compile r051.stan with CmdStan and set --executable to the resulting program");
            Pin file = Pin.read(program);
            m.put("executable_sha256",file.sha256());
            int chains = option(o,m,"chains",4,1);
            int warmup = option(o,m,"warmup",2000,1);
            int samples = option(o,m,"samples",2000,6);
            int seed = option(o,m,"seed",365,0);
            int timeout = option(o,m,"timeout",3600,1);
            for (int p=1; p<=3; p++) {
                groups.put(p,LooStan.sample(program,dir,data.beta,data.se2,ALPHA,p,chains,warmup,samples,seed,timeout,delta,w));
                file.check();
            }
        }
        try (var pars = output(dir,"parameters.tsv","prior","parameter","mean","sd","q025","median","q975","rhat");
             var post = output(dir,"classification.tsv","prior","id","null","female_biased","equal","male_biased","class");
             var saved = output(dir,"draws.tsv","prior","chain","draw","pi0","pi1","pi2","pi3","sigma2")) {
            for (int p=1; p<=3; p++) {
                var sample = groups.get(p);
                if (sample==null) throw new IOException("Include all three priors in --draws");
                var fit = new LooAnalysis.Scorer(Integer.toString(p),sample.size(),points);
                fits.add(fit);
                for (var d : sample)
                    saved.printRecord(p,d.chain(),d.draw(),d.pi()[0],d.pi()[1],d.pi()[2],d.pi()[3],d.sigma2());
                var plug = summary(p,sample,pars,o.containsKey("draws") ? w : null);
                int chains = sample.get(sample.size()-1).chain();
                if (chains<2 && o.containsKey("draws")) w.add("Prior "+p+" has one chain. Use multiple chains to check convergence.");
                for (int i=0; i<data.ids.size(); i++) {
                    String id = data.ids.get(i);
                    var site = new Site(data.beta[i],data.se2[i]);
                    double[] ll = new double[sample.size()];
                    for (int j=0; j<ll.length; j++) ll[j] = site.evaluate(sample.get(j));
                    fit.add(id,ll,LooAnalysis.efficiency(ll,chains));
                    site.evaluate(plug);
                    double[] pr = site.responsibilities;
                    int best = 0;
                    for (int k=1; k<4; k++) if (pr[k]>pr[best]) best = k;
                    post.printRecord(p,id,pr[0],pr[1],pr[2],pr[3],pr[best]>0.8 ? CLASSES[best] : "uncategorized");
                }
            }
        }
    }

    private static int option(Map<String,String> o, Map<String,Object> m, String key, int d, int min) {
        int v = FollowupSupport.integer(o,key,d,min,Integer.MAX_VALUE);
        m.put(key,v);
        return v;
    }

    private static Data read(Path path) throws IOException {
        String[] columns = {"female_beta","female_se","male_beta","male_se"};
        var ids = new LinkedHashSet<String>();
        var b = new ArrayList<double[]>();
        var v = new ArrayList<double[]>();
        try (var input = open(path,"id",columns[0],columns[1],columns[2],columns[3])) {
            for (var r : input) {
                if (!ids.add(field(r,"id"))) throw new IOException("Repeated variant ID at row "+r.getRecordNumber());
                double[] beta = new double[2], var = new double[2];
                for (int j=0; j<2; j++) {
                    beta[j] = number(r.get(columns[2*j]),columns[2*j]);
                    double se = number(r.get(columns[2*j+1]),columns[2*j+1]);
                    var[j] = se*se;
                    if (!(se>0 && Double.isFinite(var[j]) && Double.isFinite(1/var[j])))
                        throw new IOException("Use positive finite standard errors of representable variance");
                }
                b.add(beta);
                v.add(var);
            }
        }
        if (ids.size()<2) throw new IOException("Supply two or more independent variants");
        return new Data(List.copyOf(ids),b.toArray(double[][]::new),v.toArray(double[][]::new));
    }

    private static void draws(Path path, Map<Integer,List<LooStan.Draw>> groups) throws IOException {
        try (var input = open(path,"prior","chain","draw","pi0","pi1","pi2","pi3","sigma2")) {
            for (var r : input) {
                int p = positive(field(r,"prior"),"prior");
                int c = positive(field(r,"chain"),"chain");
                int d = positive(field(r,"draw"),"draw");
                if (p>3) throw new IOException("Use prior 1, 2 or 3");
                var sample = groups.computeIfAbsent(p,k -> new ArrayList<>());
                int last = sample.isEmpty() ? 0 : sample.get(sample.size()-1).chain();
                if (c<last || c>last+1)
                    throw new IOException("Use consecutive chain blocks starting at one for each prior");
                double[] pi = new double[4];
                double total = 0;
                for (int j=0; j<4; j++) {
                    pi[j] = number(r.get("pi"+j),"pi"+j);
                    if (!(pi[j]>0 && pi[j]<1)) throw new IOException("Use positive weights below one");
                    total += pi[j];
                }
                double s = number(r.get("sigma2"),"sigma2");
                if (Math.abs(total-1)>1e-10 || s<=0 || (p==1 && s>1))
                    throw new IOException("Verify full-precision weights sum to one and variance is within prior support");
                sample.add(new LooStan.Draw(c,d,pi,s));
            }
        }
    }

    private static LooStan.Draw summary(int p, List<LooStan.Draw> sample, TableWriter out,
                                        List<String> warnings) throws IOException {
        double[] rhat = LooStan.splitRhat(sample);
        double[] mean = new double[5];
        for (int k=0; k<5; k++) {
            double[] x = new double[sample.size()];
            double ss = 0;
            for (int i=0; i<x.length; i++) {
                var d = sample.get(i);
                x[i] = k<4 ? d.pi()[k] : d.sigma2();
                double delta = x[i]-mean[k];
                mean[k] += delta/(i+1);
                ss += delta*(x[i]-mean[k]);
            }
            Arrays.sort(x);
            String name = k<4 ? "pi"+k : "sigma2";
            if (warnings!=null && (!Double.isFinite(rhat[k]) || rhat[k]>1.01))
                warnings.add("Prior "+p+" "+name+" has split R-hat "+rhat[k]+". Review convergence before using this fit.");
            out.printRecord(p,name,mean[k],Math.sqrt(ss/(x.length-1)),quantile(x,.025),quantile(x,.5),
                    quantile(x,.975),rhat[k]);
        }
        return new LooStan.Draw(0,0,Arrays.copyOf(mean,4),mean[4]);
    }

    private static double quantile(double[] x, double q) {
        double a = q*(x.length-1);
        int j = (int)a;
        return x[j]+(a-j)*(x[(int)Math.ceil(a)]-x[j]);
    }

    /** Rank-one Gaussian updates relative to the null. Reuse the four terms for classification. */
    private static final class Site {
        final double[] h = new double[4], q = new double[4], responsibilities = new double[4];
        final double nullLp;

        Site(double[] beta, double[] se2) {
            double f = 1/se2[0], m = 1/se2[1];
            nullLp = -Math.log(2*Math.PI)-0.5*(Math.log(se2[0])+Math.log(se2[1])
                    +f*beta[0]*beta[0]+m*beta[1]*beta[1]);
            for (int k=1; k<4; k++) {
                double a = k==1 ? ALPHA : 1, b = k==3 ? ALPHA : 1;
                h[k] = a*a*f+b*b*m;
                double v = a*f*beta[0]+b*m*beta[1];
                q[k] = v*v/h[k];
            }
        }

        double evaluate(LooStan.Draw d) throws IOException {
            double peak = Double.NEGATIVE_INFINITY, sum = 0;
            for (int k=0; k<4; k++) {
                double t = d.sigma2()*h[k];
                double x = Math.log(d.pi()[k])+0.5*(q[k]*(t/(1+t))-Math.log1p(t));
                responsibilities[k] = x;
                peak = Math.max(peak,x);
            }
            for (int k=0; k<4; k++) sum += responsibilities[k] = Math.exp(responsibilities[k]-peak);
            for (int k=0; k<4; k++) responsibilities[k] /= sum;
            double ll = nullLp+peak+Math.log(sum);
            if (!Double.isFinite(ll)) throw new IOException("Nonfinite density. Verify the scales of effects and variances");
            return ll;
        }
    }
}
