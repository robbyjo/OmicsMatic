/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;

final class TissueGrouping {
    private TissueGrouping() {}
    record Result(double[][] labels,int geneClusters,int cellClusters) {}

    static double[][] features(double[][] x,int pcs,SpageRandomState random) throws IOException {
        int n=x.length,p=x[0].length;
        double[][] scaled=new double[n][p];
        for (int j=0;j<p;j++) {
            double sum=0;
            for (double[] row:x) {
                if (!Double.isFinite(row[j])) throw new IOException("PCA and clustering require finite expression");
                sum+=row[j];
            }
            double mean=sum/n, squares=0;
            for (double[] row:x) squares+=(row[j]-mean)*(row[j]-mean);
            double sd=Math.sqrt(squares/n);
            double eps=Math.ulp(1.0);
            boolean constant=sd*sd<=n*eps*sd*sd+Math.pow(n*mean*eps,2);
            for (int i=0;i<n;i++) scaled[i][j]=(x[i][j]-mean)/(constant?1:sd);
        }
        if (pcs==0) return scaled;
        if (pcs<1 || pcs>Math.min(n,p)) throw new IOException("PCA dimension exceeds observations or features in an uncertainty group. Check --n-pc, --n-pc2 and --weight-n-pc");
        for (int j=0;j<p;j++) {
            double center=0;
            for (double[] row:scaled) center+=row[j];
            center/=n;
            for (double[] row:scaled) row[j]-=center;
        }
        var m=new Array2DRowRealMatrix(scaled,false);
        if (SpageRandomizedPca.selected(n,p,pcs)) return SpageRandomizedPca.scores(m,pcs,random);
        var svd=new SingularValueDecomposition(m);
        return SpageRandomizedPca.scaledScores(svd.getU(),svd.getSingularValues(),pcs);
    }

    static Result group(double[][] g,boolean old,String method,String kArg,String k2Arg,int pc,int pc2,
                        SpageRandomState state) throws IOException {
        int n=g.length,p=g[0].length;
        double[][] labels=new double[n][p];
        if ("none".equals(method)) return new Result(labels,1,1);
        if (!method.equals("kmeans_gene_cell") && !(old && Set.of("kmeans_gene","kmeans_cell").contains(method)))
            throw new IOException("Choose kmeans_gene_cell, none, or supply original group labels");
        boolean cellsOnly=method.equals("kmeans_cell");
        var first=features(cellsOnly?g:new Array2DRowRealMatrix(g,false).transpose().getData(),pc,old?state:new SpageRandomState(444));
        int k=count(first,kArg);
        int[] genes=cluster(first,k);
        if (!method.equals("kmeans_gene_cell")) {
            for (int i=0;i<n;i++) for (int j=0;j<p;j++) labels[i][j]=cellsOnly?genes[i]:genes[j];
            return new Result(labels,cellsOnly?1:k,cellsOnly?k:1);
        }
        int k2=k2Arg.equals("auto") ? count(features(g,old && pc==0?0:pc2,old?state:new SpageRandomState(444)),k2Arg)
                                   : Integer.parseInt(k2Arg);
        int next=0;
        for (int group:Arrays.stream(genes).distinct().sorted().toArray()) {
            int[] cols=java.util.stream.IntStream.range(0,p).filter(j->genes[j]==group).toArray();
            int[] cl=new int[n];
            if (k2>1 || old) {
                double[][] sub=new double[n][cols.length];
                for (int i=0;i<n;i++) for (int j=0;j<cols.length;j++) sub[i][j]=g[i][cols[j]];
                cl=cluster(features(sub,pc2,old?state:new SpageRandomState(444)),k2);
            } else if (k2<1) throw new IOException("--k2 must be positive or auto");
            for (int c:Arrays.stream(cl).distinct().sorted().toArray()) {
                for (int i=0;i<n;i++) if (cl[i]==c) for (int j:cols) labels[i][j]=next;
                next++;
            }
        }
        return new Result(labels,k,k2);
    }

    private static int count(double[][] x,String spec) throws IOException {
        if (!spec.equals("auto")) return Integer.parseInt(spec);
        int best=1;double score=Double.NEGATIVE_INFINITY;
        for (int k:new int[]{2,3,4}) {
            int[] calls=cluster(x,k);
            double s=silhouette(x,calls,k);
            if (s>score) {score=s;best=k;} else break;
        }
        return best;
    }

    private static double silhouette(double[][] x,int[] labels,int k) throws IOException {
        int[] sizes=new int[k];for (int c:labels) sizes[c]++;
        long actual=Arrays.stream(sizes).filter(s->s>0).count();
        if (actual<2 || actual>=x.length) throw new IOException("Silhouette requires between 2 and n-1 occupied clusters. Supply a fixed cluster count");
        double score=0;
        for (int i=0;i<x.length;i++) {
            if (sizes[labels[i]]==1) continue;
            double[] sums=new double[k];
            for (int j=0;j<x.length;j++) sums[labels[j]]+=Math.sqrt(distance(x[i],x[j]));
            double within=sums[labels[i]]/(sizes[labels[i]]-1), nearest=Double.POSITIVE_INFINITY;
            for (int c=0;c<k;c++) if (c!=labels[i] && sizes[c]>0) nearest=Math.min(nearest,sums[c]/sizes[c]);
            if (Math.max(nearest,within)>0) score+=(nearest-within)/Math.max(nearest,within);
        }
        return score/x.length;
    }

    static int[] cluster(double[][] x,int k) throws IOException {
        if (k<1 || k>x.length) throw new IOException("Cluster count must lie between 1 and the number of observations");
        if (k==1) return new int[x.length];
        int n=x.length,p=x[0].length;
        double[][] centered=new double[n][p];
        double variance=0;
        for (int j=0;j<p;j++) {
            double mean=0; for (double[] row:x) mean+=row[j]; mean/=n;
            for (int i=0;i<n;i++) {centered[i][j]=x[i][j]-mean;variance+=centered[i][j]*centered[i][j];}
        }
        double tol=variance/(n*(double)p)*1e-4;
        var random=new SpageRandomState(444);
        double best=Double.POSITIVE_INFINITY;
        int[] winner=null;
        for (int restart=0;restart<10;restart++) {
            double[][] centers=initial(centered,k,random);
            int[] labels=new int[n]; Arrays.fill(labels,-1);
            for (int iter=0;iter<300;iter++) {
                int[] updated=assign(centered,centers);
                if (Arrays.equals(updated,labels)) break;
                labels=updated;
                double[][] next=new double[k][p];
                int[] sizes=new int[k];
                for (int i=0;i<n;i++) {
                    int c=labels[i]; sizes[c]++;
                    for (int j=0;j<p;j++) next[c][j]+=centered[i][j];
                }
                if (Arrays.stream(sizes).anyMatch(count->count==0)) {
                    Integer[] far=new Integer[n];
                    for (int i=0;i<n;i++) far[i]=i;
                    int[] assigned=labels;double[][] previous=centers;
                    Arrays.sort(far,Comparator.<Integer>comparingDouble(i->distance(centered[i],previous[assigned[i]])).reversed());
                    int pos=0;
                    for (int c=0;c<k;c++) if (sizes[c]==0) {
                        while (pos<n && sizes[labels[far[pos]]]<=1) pos++;
                        if (pos==n) throw new IOException("Unable to relocate an empty K-means cluster");
                        int row=far[pos++],old=labels[row];sizes[old]--;sizes[c]++;
                        for (int j=0;j<p;j++) {next[old][j]-=centered[row][j];next[c][j]=centered[row][j];}
                    }
                }
                double shift=0;
                for (int c=0;c<k;c++) {
                    for (int j=0;j<p;j++) next[c][j]/=sizes[c];
                    shift+=distance(next[c],centers[c]);
                }
                centers=next;
                if (shift<=tol) break;
            }
            labels=assign(centered,centers);
            double inertia=0;for (int i=0;i<n;i++) inertia+=distance(centered[i],centers[labels[i]]);
            if (inertia<best && (winner==null || !samePartition(labels,winner,k))) {best=inertia;winner=labels;}
        }
        return winner;
    }

    private static boolean samePartition(int[] a,int[] b,int k) {
        int[] map=new int[k];Arrays.fill(map,-1);
        for (int i=0;i<a.length;i++) {
            if (map[a[i]]<0) map[a[i]]=b[i];
            else if (map[a[i]]!=b[i]) return false;
        }
        return true;
    }

    private static int[] assign(double[][] x,double[][] centers) {
        int[] labels=new int[x.length];
        for (int i=0;i<x.length;i++) {
            double best=Double.POSITIVE_INFINITY;
            for (int c=0;c<centers.length;c++) {
                double d=distance(x[i],centers[c]);
                if (d<best) {best=d;labels[i]=c;}
            }
        }
        return labels;
    }

    private static double[][] initial(double[][] x,int k,SpageRandomState rng) {
        double[][] centers=new double[k][];
        centers[0]=x[rng.below(x.length)];
        double[] min=new double[x.length];
        for (int i=0;i<x.length;i++) min[i]=distance(x[i],centers[0]);
        int trials=2+(int)Math.log(k);
        for (int c=1;c<k;c++) {
            double[] cumulative=new double[x.length];double potential=0;
            for (int i=0;i<x.length;i++) cumulative[i]=(potential+=min[i]);
            double[] bestDistances=null;int bestCandidate=0;double best=Double.POSITIVE_INFINITY;
            for (int t=0;t<trials;t++) {
                double draw=rng.uniform()*potential;
                int lo=0,hi=x.length-1;
                while (lo<hi) {int mid=(lo+hi)>>>1;if (cumulative[mid]<draw) lo=mid+1;else hi=mid;}
                double[] next=new double[x.length];double total=0;
                for (int i=0;i<x.length;i++) {next[i]=Math.min(min[i],distance(x[i],x[lo]));total+=next[i];}
                if (total<best) {best=total;bestCandidate=lo;bestDistances=next;}
            }
            centers[c]=x[bestCandidate];min=bestDistances;
        }
        return centers;
    }

    private static double distance(double[] a,double[] b) {
        double sum=0;for (int j=0;j<a.length;j++) {double d=a[j]-b[j];sum+=d*d;}
        return sum;
    }
}
