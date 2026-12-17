/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.jlinalg.stats.SklearnPca;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** SHAPMAT 0.1.5 customPCA, case selection, k-means and elbow statistics. */
final class ShapmatCli {
    private ShapmatCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) {
            out.print("""
                    shapmat cluster --input SHAP.tsv --out NEW [--clusters 4] [--scale false]
                        [--elbow true] [--elbow-seed 0]
                    Use sample, case (0 or 1), then at least two signed SHAP features.
                    Fit PC1 and PC2 using all rows, then cluster cases only. Supply at least
                    ten cases for the original elbow curve or explicitly set --elbow false.
                    SKIP3. Restore missing inputs. FAIL2. Check table, sample count and options.
                    See docs/literature/shapmat.md for settings and interpretation.
                    """);
            return 0;
        }
        try {
            if (!args[0].equals("cluster")) throw new IOException("Choose cluster");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","out","clusters","scale","elbow","elbow-seed"));
            return VariantScoreAnalysis.execute("shapmat","cluster",opt,out,err,(dir,m,w)->analyze(opt,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See shapmat --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        boolean scale=FollowupSupport.bool(opt,"scale",false);
        boolean elbow=FollowupSupport.bool(opt,"elbow",true);
        if (!elbow && opt.containsKey("elbow-seed")) throw new IOException("Remove --elbow-seed when --elbow false");
        int seed=FollowupSupport.integer(opt,"elbow-seed",0,0,Integer.MAX_VALUE);
        Pin input=input(opt,"input");
        var ids=new ArrayList<String>();
        var seen=new HashSet<String>();
        var cases=new ArrayList<Integer>();
        var matrix=new ArrayList<double[]>();
        try (var table=open(input.path(),"sample","case")) {
            var header=table.getHeaderNames();
            if (header.size()<4 || !header.subList(0,2).equals(List.of("sample","case")))
                throw new IOException("Start with sample, case and at least two named SHAP columns");
            for (var row:table) {
                String id=field(row,"sample");
                if (!seen.add(id)) throw new IOException("Duplicate sample "+id);
                switch (field(row,"case")) {
                    case "1" -> cases.add(ids.size());
                    case "0" -> { }
                    default -> throw new IOException("Use case 0 or 1 at sample "+id);
                }
                ids.add(id);
                double[] x=new double[header.size()-2];
                for (int j=0;j<x.length;j++) x[j]=number(field(row,header.get(j+2)),header.get(j+2));
                matrix.add(x);
            }
        }
        input.check();
        int k=positive(opt.getOrDefault("clusters","4"),"clusters");
        if (ids.size()<2 || k>cases.size()) throw new IOException("Supply two or more samples and at least --clusters cases");
        if (elbow && cases.size()<10) throw new IOException("The 1 to 10 elbow curve needs ten cases. Use --elbow false to omit it");
        double[][] x=matrix.toArray(double[][]::new);
        var pca=project(x,scale,warnings);
        double[][] pc=pca.scores;
        double[][] selected=cases.stream().map(i->pc[i].clone()).toArray(double[][]::new);
        double sumSquares=center(selected,false);
        double tolerance=1e-4*sumSquares/(2.0*selected.length);
        Fit fit=kmeans(selected,k,new SpageRandomState(0),10,1000,tolerance);
        m.put("input_sha256",input.sha256()); m.put("shapmat","0.1.5"); m.put("sklearn","1.2.2");
        m.put("samples",ids.size()); m.put("cases",cases.size()); m.put("features",x[0].length);
        m.put("scale",scale); m.put("solver",pca.solver); m.put("clusters",k);
        m.put("wcss",fit.wcss); m.put("fit_seed",0); m.put("elbow",elbow);
        try (var scores=output(dir,"scores.tsv","sample","PC1","PC2");
             var variance=output(dir,"variance.tsv","PC","explained_variance_ratio","cumulative_rounded");
             var labels=output(dir,"clusters.tsv","sample","PC1","PC2","cluster")) {
            for (int i=0;i<ids.size();i++) scores.printRecord(ids.get(i),pc[i][0],pc[i][1]);
            double cumulative=0;
            for (int j=0;j<2;j++) {
                cumulative+=Math.rint(1000*pca.ratio[j])/1000;
                variance.printRecord("PC"+(j+1),pca.ratio[j],cumulative);
            }
            for (int i=0;i<cases.size();i++) {
                int r=cases.get(i);
                labels.printRecord(ids.get(r),pc[r][0],pc[r][1],fit.labels[i]+1);
            }
        }
        if (elbow) {
            m.put("elbow_seed",seed);
            warnings.add("SHAPMAT uses ambient NumPy randomness for the elbow curve. Recorded seed "+seed+
                    " applies only to elbow.tsv. The final fit uses ten starts and seed 0. Inspect the curve before interpreting groups.");
            var rng=new SpageRandomState(seed);
            try (var curve=output(dir,"elbow.tsv","k","wcss")) {
                for (int i=1;i<=10;i++) curve.printRecord(i,kmeans(selected,i,rng,1,300,tolerance).wcss);
            }
        }
        warnings.add("The cluster numbers identify statistical groups in this fit only. They carry no clinical labels.");
    }

    private static double center(double[][] x,boolean scale) throws IOException {
        double total=0;
        for (int j=0;j<x[0].length;j++) {
            double mean=0,ss=0;
            for (double[] row:x) mean+=row[j];
            mean/=x.length;
            for (double[] row:x) { row[j]-=mean; ss+=row[j]*row[j]; }
            if (!Double.isFinite(ss)) throw new IOException("Numerical overflow. Check SHAP scales");
            double variance=ss/x.length;
            double sd=Math.sqrt(variance);
            double error=x.length*Math.ulp(1.0);
            if (scale && variance>error*variance+Math.pow(error*mean,2)) {
                for (double[] row:x) row[j]/=sd;
                total+=x.length;
            } else total+=ss;
        }
        if (!Double.isFinite(total)) throw new IOException("Numerical overflow. Check SHAP scales");
        return total;
    }

    private record Projection(double[][] scores,double[] ratio,String solver) {}
    private static Projection project(double[][] x,boolean scale,List<String> warnings) throws IOException {
        if (scale) center(x,true);
        if (!SpageRandomizedPca.selected(x.length,x[0].length,2)) {
            var fit=SklearnPca.fit(x,2,null,SklearnPca.Orientation.SAMPLE);
            if (fit.zeroTotalVariance()) throw new IOException("SHAP columns have no variance");
            if (fit.nonUniqueAxes() || fit.ambiguousSign()) warnings.add("PCA has ambiguous axes or signs. Check ties and near-zero variance.");
            // Like PCA.transform, project identical input rows identically, even at a tied score.
            double[][] scores=new double[x.length][2];
            for (int i=0;i<x.length;i++) {
                for (int j=0;j<x[i].length;j++) {
                    double value=x[i][j]-fit.means()[j];
                    scores[i][0]+=value*fit.loadings()[j][0];
                    scores[i][1]+=value*fit.loadings()[j][1];
                }
            }
            return new Projection(scores,fit.explainedVarianceRatio(),"full");
        }
        double total=center(x,false);
        if (total==0) throw new IOException("SHAP columns have no variance");
        var a=new Array2DRowRealMatrix(x,false);
        var fit=SpageRandomizedPca.fit(a,2,new SpageRandomState(0));
        double[][] scores=a.multiply(fit.loadings()).getData();
        // PCA.transform uses X times the loadings. sklearn 1.2 signs these using the fitted U,
        // which may differ from the projections of X in the approximate decomposition.
        var basis=SpageRandomizedPca.scores(a,2,new SpageRandomState(0));
        double[] ratio=new double[2];
        for (int j=0;j<2;j++) {
            double pivot=0;
            for (double[] row:basis) if (Math.abs(row[j])>Math.abs(pivot)) pivot=row[j];
            if (pivot<0) for (double[] row:scores) row[j]=-row[j];
            double singular=fit.singularValues()[j];
            ratio[j]=singular*singular/total;
            if (!Double.isFinite(ratio[j])) throw new IOException("Unstable randomized PCA. Check SHAP scales");
        }
        warnings.add("The scikit-learn auto policy selected randomized PCA. Near ties can change cluster assignments across numerical backends.");
        return new Projection(scores,ratio,"randomized");
    }

    private record Fit(int[] labels,double wcss) {}
    private static Fit kmeans(double[][] x,int k,SpageRandomState rng,int starts,int limit,double tol) throws IOException {
        Fit best=null;
        for (int trial=0;trial<starts;trial++) {
            double[][] centers=initial(x,k,rng);
            int[] labels=new int[x.length];
            Arrays.fill(labels,-1);
            for (int iter=0;iter<limit;iter++) {
                if (!assign(x,centers,labels)) break;
                double[][] updated=new double[k][2];
                int[] size=new int[k];
                for (int i=0;i<x.length;i++) {
                    int c=labels[i];
                    size[c]++;
                    updated[c][0]+=x[i][0];
                    updated[c][1]+=x[i][1];
                }
                double shift=0;
                for (int c=0;c<k;c++) {
                    if (size[c]==0) throw new IOException("Empty cluster at k="+k+". Check tied PC scores and reduce k or disable the elbow curve");
                    updated[c][0]/=size[c];
                    updated[c][1]/=size[c];
                    shift+=distance(centers[c],updated[c]);
                }
                centers=updated;
                if (shift<=tol || iter+1==limit) { assign(x,centers,labels); break; }
            }
            double wcss=0;
            for (int i=0;i<x.length;i++) wcss+=distance(x[i],centers[labels[i]]);
            if (!Double.isFinite(wcss)) throw new IOException("Nonfinite WCSS. Check input scale");
            if (best==null || (wcss<best.wcss && !same(labels,best.labels,k))) best=new Fit(labels,wcss);
        }
        if (Arrays.stream(best.labels).distinct().count()!=k)
            throw new IOException("Fewer groups than requested at k="+k+". Check tied PC scores, reduce k or disable the elbow curve");
        return best;
    }

    private static boolean same(int[] a,int[] b,int k) {
        int[] map=new int[k];
        Arrays.fill(map,-1);
        for (int i=0;i<a.length;i++) {
            if (map[a[i]]<0) map[a[i]]=b[i];
            else if (map[a[i]]!=b[i]) return false;
        }
        return true;
    }

    private static boolean assign(double[][] x,double[][] centers,int[] labels) {
        boolean changed=false;
        for (int i=0;i<x.length;i++) {
            int c=0;
            double min=distance(x[i],centers[0]);
            for (int j=1;j<centers.length;j++) {
                double d=distance(x[i],centers[j]);
                if (d<min) { min=d; c=j; }
            }
            if (labels[i]!=c) { labels[i]=c; changed=true; }
        }
        return changed;
    }

    private static double distance(double[] a,double[] b) {
        double dx=a[0]-b[0],dy=a[1]-b[1];
        return dx*dx+dy*dy;
    }

    // NumPy legacy randint for the first row, then greedy k-means++ trials by cumulative squared distance.
    private static double[][] initial(double[][] x,int k,SpageRandomState rng) throws IOException {
        var centers=new double[k][];
        centers[0]=x[rng.below(x.length)];
        double[] nearest=new double[x.length];
        Arrays.fill(nearest,Double.POSITIVE_INFINITY);
        int tries=2+(int)Math.log(k);
        for (int c=1;c<k;c++) {
            double sum=0;
            for (int i=0;i<x.length;i++) {
                nearest[i]=Math.min(nearest[i],distance(centers[c-1],x[i]));
                sum+=nearest[i];
            }
            if (!(sum>0) || !Double.isFinite(sum))
                throw new IOException("Cannot initialize k="+k+". Check distinct case scores and scale, reduce k or disable the elbow curve");
            double best=Double.POSITIVE_INFINITY;
            for (int t=0;t<tries;t++) {
                double target=rng.uniform()*sum,cumulative=nearest[0];
                int candidate=0;
                while (cumulative<target && candidate<x.length-1) cumulative+=nearest[++candidate];
                double cost=0;
                for (int i=0;i<x.length;i++) cost+=Math.min(nearest[i],distance(x[candidate],x[i]));
                if (cost<best) { best=cost; centers[c]=x[candidate]; }
            }
        }
        return centers;
    }
}
