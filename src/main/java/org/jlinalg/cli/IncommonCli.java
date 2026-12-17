/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Gamma;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R018. Integrate the single-sample INCOMMON posterior on prepared mutation counts and priors. */
final class IncommonCli {
    private IncommonCli() {}
    private static final String HELP = """
            incommon fit --counts COUNTS.tsv --prior STATES.tsv --purity NUMBER
              --alpha-eta SHAPE --beta-eta RATE [--purity-error 0.05] [--k-max 8] [--nodes 4096] --out NEW
              One sample per run. Supply sample, mutation, DP and NV. The resolved prior columns
              are mutation, k, m and n (positive Dirichlet weight for every 1 <= m <= k <= k-max).
              Estimates marginal posterior probabilities by numerical integration. Check warnings
              and grid stability. Research only. See docs/literature/incommon.md for limits.
              SKIP3. Restore missing inputs. FAIL2. Check priors, counts and integration resolution.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("fit")) throw new IllegalArgumentException("Choose fit");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("counts","prior","purity",
                    "purity-error","alpha-eta","beta-eta","k-max","nodes","out"));
            return VariantScoreAnalysis.execute("incommon","fit",opts,out,err,(dir,meta,warnings) -> {
                Pin counts=input(opts,"counts"), prior=input(opts,"prior");
                int k=FollowupSupport.integer(opts,"k-max",8,1,100);
                int nodes=FollowupSupport.integer(opts,"nodes",4096,256,65536);
                if (nodes%2!=0) throw new IOException("Use an even number of nodes");
                double p=number(FollowupSupport.required(opts,"purity"),"purity");
                double sd=FollowupSupport.number(opts,"purity-error",0.05);
                double shape=number(FollowupSupport.required(opts,"alpha-eta"),"alpha-eta");
                double rate=number(FollowupSupport.required(opts,"beta-eta"),"beta-eta");
                double concentration=p*(1-p)/(sd*sd)-1;
                if (!(p>0 && p<1 && sd>0 && concentration>0 && Double.isFinite(concentration)
                        && shape>0 && rate>0))
                    throw new IOException("Require 0 < purity < 1, 0 < error^2 < purity*(1-purity) and positive gamma shape/rate");
                var mutations=new LinkedHashMap<String,Observation>();
                String sample=null;
                try (var table=open(counts.path(),"sample","mutation","DP","NV")) {
                    for (var row : table) {
                        String id=field(row,"mutation"), current=field(row,"sample");
                        if (sample!=null && !sample.equals(current)) throw new IOException("Split counts by sample");
                        sample=current;
                        int dp=positive(field(row,"DP"),"DP"), nv=Integer.parseInt(field(row,"NV"));
                        if (nv<0 || nv>dp) throw new IOException("Require 0 <= NV <= DP for " + id);
                        long num=mutations.size()+1L;
                        if (nodes*(1+num*(k-1))>10_000_000L || nodes*num*(1+num*(k-1))*k>500_000_000L)
                            throw new IOException("Sample exceeds integration budget. Use upstream sampling for large panels.");
                        if (mutations.put(id,new Observation(id,dp,nv,k))!=null)
                            throw new IOException("Duplicate mutation " + id);
                    }
                }
                if (mutations.isEmpty()) throw new IOException("No mutations in counts");
                try (var table=open(prior.path(),"mutation","k","m","n")) {
                    for (var row : table) {
                        String id=field(row,"mutation");
                        var obs=mutations.get(id);
                        if (obs==null) throw new IOException("Unmatched prior mutation " + id);
                        int a=positive(field(row,"k"),"k"), b=positive(field(row,"m"),"m");
                        double n=number(field(row,"n"),"n");
                        if (a>k || b>a || n<=0 || obs.weights[index(a,b)]!=0)
                            throw new IOException("Invalid or duplicate (k,m,n) prior for " + id);
                        obs.weights[index(a,b)]=n;
                    }
                }
                counts.check();
                prior.check();
                for (var obs : mutations.values()) {
                    obs.normalize();
                    shape+=obs.dp;
                }
                var model=new Model(new ArrayList<>(mutations.values()),k,p*concentration,(1-p)*concentration,shape,rate);
                meta.put("counts_sha256",counts.sha256());
                meta.put("prior_sha256",prior.sha256());
                meta.put("nodes",nodes);
                meta.put("k_max",k);
                meta.put("prior_purity",p);
                meta.put("prior_purity_sd",sd);
                meta.put("alpha_eta",Double.parseDouble(opts.get("alpha-eta")));
                meta.put("beta_eta",rate);
                model.report(dir,sample,nodes,warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See incommon --help.");
            return 2;
        }
    }

    private static int index(int k,int m) { return k*(k-1)/2+m-1; }

    private record Observation(String id,int dp,int nv,double[] weights) {
        Observation(String id,int dp,int nv,int k) { this(id,dp,nv,new double[k*(k+1)/2]); }
        void normalize() throws IOException {
            double sum=Arrays.stream(weights).sum();
            if (!Double.isFinite(sum)) throw new IOException("Prior weight overflow for "+id);
            for (int i=0;i<weights.length;i++) {
                if (!(weights[i]>0)) throw new IOException("Incomplete state prior for "+id);
                weights[i]=Math.log(weights[i])-Math.log(sum);
            }
        }
    }

    private static double add(double x,double y) {
        if (x==Double.NEGATIVE_INFINITY) return y;
        if (y==Double.NEGATIVE_INFINITY) return x;
        return Math.max(x,y)+Math.log1p(Math.exp(-Math.abs(x-y)));
    }


    private static double[] empty(int n) {
        double[] values=new double[n];
        Arrays.fill(values,Double.NEGATIVE_INFINITY);
        return values;
    }

    private static double logistic(double x) { return 1/(1+Math.exp(-x)); }

    // Shape already includes sum(DP). Collapse the common per-copy rate by gamma conjugacy.
    // Given purity p, the posterior rate depends only on c = sum_i(k_i-1).
    private record Model(List<Observation> rows,int kMax,double alpha,double beta,double shape,double rate) {
        double posteriorRate(double p,int c) {
            return rate+2*rows.size()+(c-rows.size())*p;
        }

        // One observation per Dirichlet simplex means only its prior mean remains.
        // Combine Poisson and binomial terms first to cancel powers of the VAF denominator.
        void integrateNode(double p,double normal,double common,double[] joint,double[][] totals) {
            int n=rows.size();
            double[][] states=new double[n][], copies=new double[n][], prefix=new double[n+1][];
            prefix[0]=new double[]{0};
            for (int i=0;i<n;i++) {
                var obs=rows.get(i);
                states[i]=new double[obs.weights.length];
                copies[i]=empty(kMax);
                for (int k=1;k<=kMax;k++) for (int m=1;m<=k;m++) {
                    int h=index(k,m);
                    states[i][h]=obs.weights[h]+obs.nv*Math.log(m)+(obs.dp-obs.nv)*Math.log(2*normal+(k-m)*p);
                    copies[i][k-1]=add(copies[i][k-1],states[i][h]);
                }
                prefix[i+1]=empty(prefix[i].length+kMax-1);
                for (int c=0;c<prefix[i].length;c++) for (int b=0;b<kMax;b++)
                    prefix[i+1][c+b]=add(prefix[i+1][c+b],prefix[i][c]+copies[i][b]);
            }
            double[] suffix=new double[joint.length];
            for (int c=0;c<suffix.length;c++) {
                suffix[c]=-shape*Math.log(posteriorRate(p,c));
                joint[c]=common+prefix[n][c]+suffix[c];
            }
            // A reverse pass gives the weight of all other mutations for every focal copy count.
            for (int i=n-1;i>=0;i--) {
                double[] context=empty(kMax), before=empty(prefix[i].length);
                for (int c=0;c<before.length;c++) for (int b=0;b<kMax;b++) {
                    context[b]=add(context[b],prefix[i][c]+suffix[c+b]);
                    before[c]=add(before[c],copies[i][b]+suffix[c+b]);
                }
                for (int k=1;k<=kMax;k++) for (int m=1;m<=k;m++) {
                    int h=index(k,m);
                    totals[i][h]=add(totals[i][h],common+context[k-1]+states[i][h]);
                }
                suffix=before;
            }
        }

        double etaMedian(double[][] mass,double[] purity) throws IOException {
            double lo=0, hi=4*(shape+10)/(rate+rows.size());
            for (int step=0;step<48;step++) {
                double mid=(lo+hi)/2, cdf=0;
                for (int j=0;j<mass.length;j++) for (int c=0;c<mass[j].length;c++) {
                    if (mass[j][c]<1e-17) continue;
                    cdf+=mass[j][c]*Gamma.cumulative(mid*posteriorRate(purity[j],c),shape,1,true,false);
                }
                if (!Double.isFinite(cdf)) throw new IOException("Gamma CDF failed. Review eta parameters.");
                if (cdf<0.5) lo=mid;
                else hi=mid;
            }
            return (lo+hi)/2;
        }

        void report(Path dir,String sample,int nodes,List<String> warnings) throws IOException {
            int n=rows.size(), width=1+n*(kMax-1);
            long nv=rows.stream().mapToLong(Observation::nv).sum();
            double[][] totals=new double[n][], joint=new double[nodes][width];
            for (int i=0;i<n;i++) totals[i]=empty(rows.get(i).weights.length);
            double step=64.0/nodes;
            double[] p=new double[nodes];
            double logZ=Double.NEGATIVE_INFINITY;
            for (int j=0;j<nodes;j++) {
                double t=-32+(j+0.5)*step;
                p[j]=logistic(t);
                double normal=logistic(-t);
                // Midpoint quadrature in logit space. The Jacobian contributes p*(1-p).
                double common=(alpha+nv)*Math.log(p[j])+beta*Math.log(normal);
                integrateNode(p[j],normal,common,joint[j],totals);
                for (double value : joint[j]) logZ=add(logZ,value);
            }
            double pMean=0, pMedian=0, etaMean=0, cdf=0, odd=0, boundary=0;
            for (int j=0;j<nodes;j++) {
                double weight=0;
                for (int c=0;c<width;c++) {
                    double w=Math.exp(joint[j][c]-logZ);
                    joint[j][c]=w;
                    weight+=w;
                    etaMean+=w*shape/posteriorRate(p[j],c);
                }
                if (weight>0.25) throw new IOException("Posterior peak unresolved. Increase --nodes or use upstream sampling.");
                if (j%2==1) odd+=weight;
                if (j<2 || j>=nodes-2) boundary+=weight;
                pMean+=p[j]*weight;
                if (cdf<0.5 && cdf+weight>=0.5) pMedian=logistic(-32+(j+(0.5-cdf)/weight)*step);
                cdf+=weight;
            }
            if (!(Math.abs(cdf-1)<1e-7 && pMedian>0 && etaMean>0 && Double.isFinite(etaMean)))
                throw new IOException("Posterior normalization failed. Check prior scales and counts.");
            if (boundary>1e-9)
                throw new IOException("Purity posterior reaches the grid boundary. Review priors or use upstream sampling.");
            if (Math.abs(odd-0.5)>1e-6)
                throw new IOException("Unresolved posterior. Increase --nodes or use upstream sampling.");
            double etaMedian=etaMedian(joint,p);
            warnings.add("Deterministic INCOMMON quadrature. Check stability with twice as many nodes. "
                    +"The state probabilities are posterior marginals. No CmdStan sampling or clinical validation.");
            try (var summary=output(dir,"sample.tsv","sample","mutations","purity_mean","purity_median","eta_mean","eta_median");
                 var calls=output(dir,"calls.tsv","sample","mutation","map_k","map_m","probability");
                 var states=output(dir,"states.tsv","sample","mutation","k","m","probability")) {
                summary.printRecord(sample,n,pMean,pMedian,etaMean,etaMedian);
                for (int i=0;i<n;i++) {
                    int bestK=1,bestM=1;
                    double sum=0;
                    for (double v : totals[i]) sum+=Math.exp(v-logZ);
                    if (!(Math.abs(sum-1)<1e-7)) throw new IOException("State probabilities failed normalization");
                    for (int k=1;k<=kMax;k++) for (int m=1;m<=k;m++) {
                        double probability=Math.exp(totals[i][index(k,m)]-logZ)/sum;
                        if (totals[i][index(k,m)]>totals[i][index(bestK,bestM)]) { bestK=k; bestM=m; }
                        states.printRecord(sample,rows.get(i).id,k,m,probability);
                    }
                    calls.printRecord(sample,rows.get(i).id,bestK,bestM,Math.exp(totals[i][index(bestK,bestM)]-logZ)/sum);
                }
            }
        }
    }
}
