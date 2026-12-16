/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.Normal;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class SemopyRecursive {
    private SemopyRecursive() {}
    record Effect(String source,String target,String effect,String path) {}
    private record Fit(double[] scales,double[][] beta,double[][] total,boolean[][] connected,
                       double[][] sigma,double[] residual,double[][][] sampling,double discrepancy) {}
    private record Estimate(double value,double se) {}
    private static final double Z95=1.959963984540054;

    private static CholeskyDecomposition positive(double[][] s) throws IOException {
        try {return new CholeskyDecomposition(new Array2DRowRealMatrix(s,false),1e-11,1e-14);}
        catch(IllegalArgumentException ex){throw new IOException("Singular or non-positive standardized covariance; supply independently varying model variables",ex);}
    }
    private static double logDet(CholeskyDecomposition chol) {
        var l=chol.getL();double v=0;
        for(int i=0;i<l.getRowDimension();i++) v+=2*Math.log(l.getEntry(i,i));
        return v;
    }

    private static Fit estimate(SemopyPaths.Graph g,double[][] data,boolean inference) throws IOException {
        int p=g.names().size(),n=data.length;
        if(n<=p) throw new IOException("Require more complete observations than modeled variables for positive-definite MLW");
        double[] mean=new double[p],sd=new double[p];
        for(int i=0;i<n;i++) for(int j=0;j<p;j++) mean[j]+=(data[i][j]-mean[j])/(i+1.0);
        for(double[] row:data) for(int j=0;j<p;j++) sd[j]=Math.hypot(sd[j],row[j]-mean[j]);
        for(int j=0;j<p;j++) {
            sd[j]/=Math.sqrt(n);
            if (!(sd[j]>0) || !Double.isFinite(sd[j])) throw new IOException("Constant or nonfinite variable: "+g.names().get(j));
        }
        double[][] s=new double[p][p]; double[] z=new double[p];
        for(double[] row:data) {
            for(int j=0;j<p;j++) z[j]=(row[j]-mean[j])/sd[j];
            for(int j=0;j<p;j++) for(int k=0;k<=j;k++) s[j][k]+=z[j]*z[k];
        }
        for(int j=0;j<p;j++) for(int k=0;k<=j;k++) s[k][j]=s[j][k]=s[j][k]/n;
        double sampleLogDet=logDet(positive(s));
        double[][] sigma=new double[p][p],beta=new double[p][],total=new double[p][p];
        double[][][] sampling=new double[p][][];
        boolean[][] connected=new boolean[p][p]; double[] residual=new double[p];
        for(int v=0;v<p;v++) {
            total[v][v]=1; connected[v][v]=true;
            int[] parents=g.parents()[v];
            if(parents.length==0) {
                for(int j=0;j<=v;j++) sigma[v][j]=sigma[j][v]=s[v][j];
                continue;
            }
            // In independent-error recursive Gaussian ML, each conditional
            // likelihood is a separate regression with variance divisor n.
            double[] cross=new double[parents.length];
            for(int a=0;a<parents.length;a++) cross[a]=s[parents[a]][v];
            beta[v]=positive(block(s,parents)).getSolver().solve(new ArrayRealVector(cross,false)).toArray();
            residual[v]=s[v][v];
            for(int a=0;a<parents.length;a++) {
                int u=parents[a]; double b=beta[v][a];
                residual[v]-=b*cross[a];
                for(int j=0;j<v;j++) {
                    total[v][j]+=b*total[u][j];
                    connected[v][j]|=connected[u][j];
                    sigma[v][j]+=b*sigma[u][j];
                }
            }
            if (!(residual[v]>0)) throw new IOException("Degenerate residual variance for "+g.names().get(v));
            for(int j=0;j<v;j++) sigma[j][v]=sigma[v][j];
            sigma[v][v]=residual[v];
            for(int a=0;a<parents.length;a++) sigma[v][v]+=beta[v][a]*sigma[v][parents[a]];
            // Expected Fisher uses model-implied parent covariance, which can
            // differ from the empirical covariance in overidentified models.
            if(inference) sampling[v]=positive(block(sigma,parents)).getSolver().getInverse()
                    .scalarMultiply(residual[v]/n).getData();
        }
        // The normal equations give tr(S Sigma^-1)=p at this conditional MLE.
        double discrepancy=inference ? logDet(positive(sigma))-sampleLogDet : 0;
        if(discrepancy<0 && discrepancy>-1e-10*p) discrepancy=0;
        if(!(discrepancy>=0) || !Double.isFinite(discrepancy)) throw new IOException("Invalid MLW discrepancy");
        return new Fit(sd,beta,total,connected,sigma,residual,sampling,discrepancy);
    }

    private static double[][] block(double[][] m,int[] indices) {
        double[][] b=new double[indices.length][indices.length];
        for(int i=0;i<indices.length;i++) for(int j=0;j<indices.length;j++) b[i][j]=m[indices[i]][indices[j]];
        return b;
    }
    private static int edge(int[] parents,int x) {
        for(int i=0;i<parents.length;i++) if(parents[i]==x) return i;
        return -1;
    }

    static List<int[]> routes(String option,SemopyPaths.Graph g) throws IOException {
        if(option==null) return List.of();
        var out=new ArrayList<int[]>();var seen=new HashSet<String>();
        for(String route:option.split(";",-1)) {
            String[] names=route.split(">",-1); int[] nodes=new int[names.length];
            if(nodes.length<3) throw new IOException("--via needs at least one intermediate, e.g. X>M>Y");
            for(int i=0;i<nodes.length;i++) {
                nodes[i]=g.names().indexOf(names[i].strip());
                if(nodes[i]<0 || i>0 && edge(g.parents()[nodes[i]],nodes[i-1])<0)
                    throw new IOException("Requested route contains an absent directed edge or variable: "+route);
            }
            if(!seen.add(Arrays.toString(nodes))) throw new IOException("Duplicate route: "+route);
            out.add(nodes);
        }
        return out;
    }

    private interface Gradient {double derivative(int target,int parent,int position);}
    private static double variance(SemopyPaths.Graph g,Fit fit,Gradient gradient) {
        double var=0;
        for(int v=0;v<g.names().size();v++) {
            int[] parents=g.parents()[v];
            double[] d=new double[parents.length];
            for(int a=0;a<d.length;a++) d[a]=gradient.derivative(v,parents[a],a);
            for(int a=0;a<d.length;a++) for(int b=0;b<d.length;b++)
                var+=d[a]*fit.sampling[v][a][b]*d[b];
        }
        return Math.max(0,var);
    }

    private static Map<Effect,Estimate> effects(SemopyPaths.Graph g,Fit f,List<int[]> routes,boolean inference) {
        var result=new LinkedHashMap<Effect,Estimate>();
        for(int j=0;j<g.names().size();j++) for(int i=0;i<j;i++) {
            if(!f.connected[j][i]) continue;
            final int to=j,from=i; double scale=f.scales[j]/f.scales[i];
            int a=edge(g.parents()[j],i);
            double direct=a<0 ? 0 : f.beta[j][a];
            for(String type:List.of("direct","indirect","total")) {
                double value=switch(type) {case "direct"->direct;case "indirect"->f.total[j][i]-direct;default->f.total[j][i];};
                // For T=(I-B)^-1, dT_to,from / dB_v,u = T_to,v * T_u,from.
                double var=inference ? variance(g,f,(v,u,k)->{
                    double d=v==to && u==from ? 1 : 0;
                    double t=f.total[to][v]*f.total[u][from];
                    return switch(type){case "direct"->d;case "indirect"->t-d;default->t;};
                }):0;
                result.put(new Effect(g.names().get(i),g.names().get(j),type,""),new Estimate(value*scale,Math.sqrt(var)*scale));
            }
        }
        for(int[] chain:routes) {
            int from=chain[0],to=chain[chain.length-1]; double factor=f.scales[to]/f.scales[from];
            double[] coefficients=new double[chain.length-1]; double product=1;
            for(int k=0;k<coefficients.length;k++) {
                int v=chain[k+1];
                coefficients[k]=f.beta[v][edge(g.parents()[v],chain[k])];
                product*=coefficients[k];
            }
            // Distinct steps of an acyclic path lie in different equations;
            // their expected-information coefficient covariance is zero.
            double var=0;
            if(inference) for(int a=0;a<coefficients.length;a++) {
                double d=1;for(int b=0;b<coefficients.length;b++) if(b!=a) d*=coefficients[b];
                int v=chain[a+1],k=edge(g.parents()[v],chain[a]);var+=d*d*f.sampling[v][k][k];
            }
            String path=String.join(">",Arrays.stream(chain).mapToObj(g.names()::get).toList());
            result.put(new Effect(g.names().get(from),g.names().get(to),"path",path),
                       new Estimate(product*factor,Math.sqrt(var)*factor));
        }
        return result;
    }

    static Map<Effect,Double> effectEstimates(SemopyPaths.Graph g,double[][] raw,List<int[]> paths) throws IOException {
        Fit f=estimate(g,raw,false);
        var out=new LinkedHashMap<Effect,Double>();
        effects(g,f,paths,false).forEach((key,value)->out.put(key,value.value));
        for(double value:out.values()) if(!Double.isFinite(value)) throw new IOException("Nonfinite effect estimate");
        return out;
    }
    private static double pvalue(double z) {return 2*Normal.cumulative(-Math.abs(z),0,1,true,false);}

    static void fit(SemopyPaths.Graph g,double[][] data,List<int[]> routes,Path work) throws IOException {
        int n=data.length;Fit f=estimate(g,data,true);
        try(var fit=VariantScoreAnalysis.output(work,"fit.tsv","observations","variables","mlw_objective","n_times_mlw");
            var paths=VariantScoreAnalysis.output(work,"paths.tsv","lval","op","rval","Estimate","Est. Std","Std. Err","z-value","p-value","parameter");
            var residuals=VariantScoreAnalysis.output(work,"residuals.tsv","variable","variance","std_error");
            var covariance=VariantScoreAnalysis.output(work,"implied-covariance.tsv","variable_1","variable_2","covariance");
            var table=VariantScoreAnalysis.output(work,"effects.tsv","source","target","effect","path","estimate","std_error","z","p","ci_low","ci_high")) {
            fit.printRecord(n,g.names().size(),f.discrepancy,n*f.discrepancy);
            for(int v=0;v<g.names().size();v++) {
                String to=g.names().get(v);double sd=f.scales[v];
                for(int k=0;k<=v;k++)
                    covariance.printRecord(to,g.names().get(k),f.sigma[v][k]*sd*f.scales[k]);
                int[] parents=g.parents()[v];
                if(parents.length==0) continue;
                double r=f.residual[v]*sd*sd;
                residuals.printRecord(to,r,r*Math.sqrt(2.0/n));
                for(int a=0;a<parents.length;a++) {
                    int u=parents[a];double factor=sd/f.scales[u];
                    double b=f.beta[v][a]*factor, se=Math.sqrt(f.sampling[v][a][a])*factor;
                    double z=b/se;
                    double standardized=f.beta[v][a]*Math.sqrt(f.sigma[u][u]/f.sigma[v][v]);
                    paths.printRecord(to,"~",g.names().get(u),b,standardized,se,z,pvalue(z),g.labels()[v][a]);
                }
            }
            for(var entry:effects(g,f,routes,true).entrySet()) {
                var key=entry.getKey();var e=entry.getValue();double se=e.se,v=e.value;
                if (!Double.isFinite(v) || !Double.isFinite(se)) throw new IOException("Unrepresentable effect "+key);
                table.printRecord(key.source,key.target,key.effect,key.path,v,se,se>0 ? v/se:"NA",se>0 ? pvalue(v/se):"NA",
                                  v-Z95*se,v+Z95*se);
            }
        }
    }
}
