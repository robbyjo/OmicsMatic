/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import jdistlib.Normal;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Baseline-category multinomial logit, with the reference-site convention used in R018. */
final class StudyMultinom {
    private StudyMultinom() {}
    private static final double Z95=1.959963984540054;
    private record Sample(String id,String site,String group,double[] numeric) {}
    private record State(double logLikelihood,double[] score,double[][] information) {}
    private record Fit(double[] beta,RealMatrix covariance,double ll,int iterations) {}

    private record Test(String tumor,String gene,String site,String group,double p) {}

    static void adjust(Path input, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                       List<String> warnings) throws IOException {
        String across=FollowupSupport.required(opts,"across");
        if (!Set.of("sites","genes").contains(across)) throw new IOException("Choose --across sites or genes");
        Map<List<String>,List<Test>> sets=new LinkedHashMap<>();
        Set<List<String>> seen=new HashSet<>();
        try (var table=open(input,"tumor","gene","site","group","p")) {
            for (var r:table) {
                var test=new Test(field(r,"tumor"),field(r,"gene"),field(r,"site"),field(r,"group"),number(field(r,"p"),"p"));
                if (test.p<0 || test.p>1) throw new IOException("Supply unadjusted P values in [0,1]");
                if (!seen.add(List.of(test.tumor,test.gene,test.site,test.group)))
                    throw new IOException("Duplicate gene, site, group and tumor combination");
                List<String> family=List.of(test.tumor,test.group,across.equals("sites")?test.gene:test.site);
                sets.computeIfAbsent(family,key -> new ArrayList<>()).add(test);
            }
        }
        if (seen.isEmpty()) throw new IOException("No tests to adjust");
        try (var result=output(dir,"results.tsv","tumor","gene","site","group","p","across","family_size","bh")) {
            for (var set:sets.values()) {
                set.sort(Comparator.comparingDouble(Test::p));
                double q=1;
                for (int i=set.size()-1;i>=0;i--) {
                    Test t=set.get(i);
                    q=Math.min(q,t.p*set.size()/(i+1));
                    result.printRecord(t.tumor,t.gene,t.site,t.group,t.p,across,set.size(),q);
                }
            }
        }
        manifest.put("tests",seen.size());
        manifest.put("families",sets.size());
        manifest.put("across",across);
        warnings.add("BH uses only supplied tests. Include every tested hypothesis before filtering. R018 Table 10 agrees with --across sites, despite the article's description of adjustment across genes.");
    }

    static void run(Path input, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String control=opts.getOrDefault("control","WT");
        List<String> adjust=opts.containsKey("adjust") ? List.of(opts.get("adjust").split(",",-1)) : List.of();
        if (control.isBlank() || new HashSet<>(adjust).size()!=adjust.size() || adjust.stream().anyMatch(
                a -> a.isBlank() || Set.of("id","site","group","(Intercept)").contains(a)))
            throw new IOException("Supply a control group and unique numeric adjustment columns");
        int limit=positive(opts.getOrDefault("maxiter","100"),"maxiter");
        Set<String> ids=new HashSet<>();
        List<Sample> data=new ArrayList<>();
        var sites=new TreeSet<String>();
        var groups=new TreeSet<String>();
        Map<String,Integer> counts=new TreeMap<>();
        try (var table=open(input,"id","site","group")) {
            if (!table.getHeaderNames().containsAll(adjust)) throw new IOException("Check --adjust column names");
            for (var row:table) {
                String id=field(row,"id"),site=field(row,"site"),group=field(row,"group");
                if (!ids.add(id)) throw new IOException("Use one independent observation per id");
                if (site.equals("NA") || group.equals("NA")) throw new IOException("Missing site or group");
                sites.add(site);
                groups.add(group);
                if (group.equals(control)) counts.merge(site,1,Integer::sum);
                double[] x=new double[adjust.size()];
                for (int j=0;j<x.length;j++) x[j]=number(field(row,adjust.get(j)),adjust.get(j));
                data.add(new Sample(id,site,group,x));
            }
        }
        if (sites.size()<2 || groups.size()<2 || counts.isEmpty())
            throw new IOException("Require at least two sites and groups including the named control");
        String baseline=opts.get("reference");
        if (baseline==null) {
            int max=Collections.max(counts.values());
            var modes=counts.keySet().stream().filter(s -> counts.get(s)==max).toList();
            if (modes.size()!=1) throw new IOException("Tied control sites. Choose one with --reference SITE and document the choice");
            baseline=modes.get(0);
        }
        if (!sites.remove(baseline)) throw new IOException("Unknown reference site");
        groups.remove(control);
        if (!Collections.disjoint(groups,adjust) || groups.contains("(Intercept)"))
            throw new IOException("Use distinct covariate and group labels");
        List<String> levels=new ArrayList<>(groups);
        levels.add(0,control);
        List<String> responses=new ArrayList<>(sites);
        responses.add(0,baseline);
        int n=data.size(), k=sites.size(), g=levels.size(), p=g+adjust.size();
        if ((long)p*k>800 || n<=p) throw new IOException("Check sample size and levels. Limit the fit to 800 coefficients");
        double[][] x=new double[n][p];
        int[] y=new int[n];
        int[][] cells=new int[g][k+1];
        for (int i=0;i<n;i++) {
            Sample row=data.get(i);
            int group=levels.indexOf(row.group);
            y[i]=responses.indexOf(row.site);
            cells[group][y[i]]++;
            x[i][0]=x[i][group]=1;
            System.arraycopy(row.numeric,0,x[i],g,row.numeric.length);
        }
        for (int[] row:cells) for (int cell:row) if (cell==0)
            throw new IOException("Empty group by site cell. Unpenalized coefficients lack a finite estimate");
        // Fit on standardized numeric columns. The same linear map restores the covariance.
        RealMatrix transform=MatrixUtils.createRealIdentityMatrix(p*k);
        for (int j=g;j<p;j++) {
            double avg=0,ss=0;
            for (int i=0;i<n;i++) {
                double d=x[i][j]-avg;
                avg+=d/(i+1);
                ss+=d*(x[i][j]-avg);
            }
            double sd=Math.sqrt(ss/n);
            if (!(sd>0 && Double.isFinite(sd))) throw new IOException("Constant or unscalable covariate "+adjust.get(j-g));
            for (double[] row:x) row[j]=(row[j]-avg)/sd;
            for (int s=0;s<k;s++) {
                transform.setEntry(p*s,p*s+j,-avg/sd);
                transform.setEntry(p*s+j,p*s+j,1/sd);
            }
        }
        Fit fit=fit(x,y,k,limit);
        double[] beta=transform.operate(fit.beta);
        RealMatrix covariance=transform.multiply(fit.covariance).multiply(transform.transpose());
        List<String> names=new ArrayList<>(levels);
        names.set(0,"(Intercept)");
        names.addAll(adjust);
        try (var coeff=output(dir,"results.tsv","site","reference","term","beta","se","z","p","odds_ratio","low95","high95");
             var pairs=output(dir,"contrasts.tsv","site","reference","group","against","beta","se","z","p","odds_ratio","low95","high95");
             var pred=output(dir,"fitted.tsv","id","site","probability")) {
            for (int s=0;s<k;s++) {
                int off=s*p;
                String label=responses.get(s+1);
                for (int j=0;j<p;j++)
                    wald(coeff,beta[off+j],covariance.getEntry(off+j,off+j),label,baseline,names.get(j));
                for (int a=1;a<g;a++) for (int b=0;b<a;b++) {
                    int u=off+a,v=off+b;
                    double variance=covariance.getEntry(u,u)+(b==0?0:covariance.getEntry(v,v)-2*covariance.getEntry(u,v));
                    wald(pairs,beta[u]-(b==0?0:beta[v]),variance,label,baseline,levels.get(a),levels.get(b));
                }
            }
            double[] prob=new double[k+1];
            for (int i=0;i<n;i++) {
                probabilities(fit.beta,x[i],prob,y[i]);
                for (int s=0;s<=k;s++) pred.printRecord(data.get(i).id,responses.get(s),prob[s]);
            }
        }
        manifest.put("reference",baseline);
        manifest.put("control",control);
        manifest.put("levels",levels);
        manifest.put("terms",names);
        manifest.put("sites",responses);
        manifest.put("rows",n);
        manifest.put("iterations",fit.iterations);
        manifest.put("log_likelihood",fit.ll);
        manifest.put("deviance",-2*fit.ll);
        manifest.put("aic",2*(k*p-fit.ll));
        warnings.add("Wald P values are unadjusted. Use the prespecified testing family for each tumor type. Each row must represent an independent observation.");
    }

    private static void wald(VariantScoreAnalysis.TableWriter writer,double b,double variance,Object... labels) throws IOException {
        double se=Math.sqrt(variance), z=b/se, upper=Math.exp(b+Z95*se),lower=Math.exp(b-Z95*se);
        if (!(se>0 && Double.isFinite(se) && Double.isFinite(z) && Double.isFinite(upper) && lower>0))
            throw new IOException("Unreliable Wald interval. Check separation, rank and measurement units");
        List<Object> row=new ArrayList<>(List.of(labels));
        row.addAll(List.of(b,se,z,2*Normal.cumulative(-Math.abs(z),0,1,true,false),Math.exp(b),lower,upper));
        writer.printRecord(row.toArray());
    }

    private static Fit fit(double[][] x,int[] y,int k,int maxiter) throws IOException {
        double[] b=new double[x[0].length*k];
        for (int step=0;step<=maxiter;step++) {
            State state=evaluate(x,y,b,k,true);
            DecompositionSolver solver;
            try {
                solver=new CholeskyDecomposition(new Array2DRowRealMatrix(state.information,false),1e-10,1e-12).getSolver();
            } catch (IllegalArgumentException ex) {
                throw new IOException("Singular information. Check separation or dependent predictors",ex);
            }
            RealVector score=new ArrayRealVector(state.score,false);
            RealVector change=solver.solve(score);
            if (change.getLInfNorm()<1e-9 && score.getLInfNorm()<1e-7) {
                var svd=new SingularValueDecomposition(new Array2DRowRealMatrix(state.information,false));
                if (!(svd.getConditionNumber()<1e12)) throw new IOException("Ill-conditioned fit. Check predictors and group counts");
                return new Fit(b,solver.getInverse(),state.logLikelihood,step);
            }
            if (step==maxiter) break;
            double improvement=score.dotProduct(change);
            boolean accepted=false;
            for (double scale=1;scale>1e-10;scale*=0.5) {
                double[] candidate=b.clone();
                for (int j=0;j<b.length;j++) candidate[j]+=scale*change.getEntry(j);
                double ll=evaluate(x,y,candidate,k,false).logLikelihood;
                if (Double.isFinite(ll) && ll>=state.logLikelihood+1e-4*scale*improvement-1e-12*x.length) {
                    b=candidate;
                    accepted=true;
                    break;
                }
            }
            if (!accepted) break;
        }
        throw new IOException("Multinomial fit did not converge. Check separation, covariates and --maxiter");
    }

    /** Returns the observed log probability without taking the log of a rounded zero. */
    private static double probabilities(double[] b,double[] x,double[] prob,int y) {
        prob[0]=0;
        double max=0;
        for (int s=1;s<prob.length;s++) {
            double eta=0;
            for (int j=0;j<x.length;j++) eta+=x[j]*b[(s-1)*x.length+j];
            prob[s]=eta;
            max=Math.max(max,eta);
        }
        double result=prob[y]-max,total=0;
        for (int s=0;s<prob.length;s++) total+=prob[s]=Math.exp(prob[s]-max);
        for (int s=0;s<prob.length;s++) prob[s]/=total;
        return result-Math.log(total);
    }

    private static State evaluate(double[][] x,int[] y,double[] b,int k,boolean derivatives) {
        int p=x[0].length,q=b.length;
        double[] score=derivatives?new double[q]:null,prob=new double[k+1];
        double[][] info=derivatives?new double[q][q]:null;
        double ll=0;
        for (int i=0;i<x.length;i++) {
            ll+=probabilities(b,x[i],prob,y[i]);
            if (!derivatives) continue;
            for (int a=0;a<q;a++) {
                int s=1+a/p;
                double xa=x[i][a%p];
                score[a]+=xa*((y[i]==s?1:0)-prob[s]);
                for (int c=0;c<=a;c++) {
                    int t=1+c/p;
                    info[a][c]+=xa*x[i][c%p]*prob[s]*((s==t?1:0)-prob[t]);
                }
            }
        }
        if (derivatives) for (int a=0;a<q;a++) for (int c=0;c<a;c++) info[c][a]=info[a][c];
        return new State(ll,score,info);
    }
}
