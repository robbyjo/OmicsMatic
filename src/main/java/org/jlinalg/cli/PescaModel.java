/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import org.apache.commons.math3.linear.EigenDecomposition;

/** Exact marginalization of the two-population PESCA target for a small, full-rank locus. */
final class PescaModel {
    static final int MAX_MARKERS=10;
    record Result(double[][] probabilities,double logEvidence,int configurations) {}
    private PescaModel() {}

    static double validateLd(double[][] ld,String pop) throws IOException {
        for(int i=0;i<ld.length;i++){
            if(ld[i].length!=ld.length || Math.abs(ld[i][i]-1)>1e-6)
                throw new IOException(pop+" LD requires a square correlation matrix with unit diagonal");
            for(int j=0;j<ld.length;j++){
                if(!Double.isFinite(ld[i][j]) || Math.abs(ld[i][j])>1+1e-7)
                    throw new IOException(pop+" LD contains an invalid signed correlation");
                if(ld[i][j]!=ld[j][i])
                    throw new IOException(pop+" LD is asymmetric at rows "+(i+1)+" and "+(j+1));
            }
        }
        double[] eig=new EigenDecomposition(new Array2DRowRealMatrix(ld)).getRealEigenvalues();
        double cutoff=ld.length*Math.ulp(1.0f)*eig[0];
        if(!(eig[eig.length-1]>cutoff))
            throw new IOException(pop+" LD is singular or unresolved at the original float precision (smallest eigenvalue "+
                    eig[eig.length-1]+", bound "+cutoff+"). Supply a full-rank marker panel or run the original sampler");
        return eig[eig.length-1];
    }

    /** The source SVD expression reduces on a positive-definite submatrix to a log determinant and quadratic form. */
    static double[] logBayes(double[] z,double[][] ld,double regionalVariance) throws IOException {
        int states=1<<z.length;
        double[] scores=new double[states];
        if(regionalVariance==0)return scores;
        for(int mask=1;mask<states;mask++){
            int rank=Integer.bitCount(mask), k=0;
            double scale=regionalVariance/rank;
            int[] snps=new int[rank];
            for(int j=0;j<z.length;j++)if((mask&(1<<j))!=0)snps[k++]=j;
            double[][] a=new double[rank][rank];double[] selected=new double[rank];
            for(int i=0;i<rank;i++){
                selected[i]=z[snps[i]];
                for(int j=0;j<rank;j++)a[i][j]=scale*ld[snps[i]][snps[j]];
                a[i][i]+=1;
            }
            var cholesky=new CholeskyDecomposition(new Array2DRowRealMatrix(a,false),1e-12,0);
            var lower=cholesky.getL();
            double logdet=0;
            for(int i=0;i<rank;i++)logdet+=2*Math.log(lower.getEntry(i,i));
            var vector=new ArrayRealVector(selected,false);
            double quadratic=vector.dotProduct(cholesky.getSolver().solve(vector));
            scores[mask]=.5*(scale*quadratic-logdet);
            if(!Double.isFinite(scores[mask]))throw new IOException("Nonfinite PESCA configuration score; check Z scores and variance parameters");
        }
        return scores;
    }

    static Result enumerate(double[] a,double[] b,double[] logPrior,int m) throws IOException {
        int masks=1<<m;
        // n00,n01,n10,n11 are the four disjoint per-marker classes, indexed as in the authors' release.
        double[] support=new double[masks*masks];
        double peak=Double.NEGATIVE_INFINITY;
        for(int x=0;x<masks;x++)for(int y=0;y<masks;y++){
            int both=Integer.bitCount(x&y), first=Integer.bitCount(x)-both, second=Integer.bitCount(y)-both;
            double score=a[x]+b[y]+(m-both-first-second)*logPrior[0]+first*logPrior[1]+second*logPrior[2]+both*logPrior[3];
            support[x*masks+y]=score;
            peak=Math.max(peak,score);
        }
        if(!Double.isFinite(peak))throw new IOException("Nonfinite PESCA configuration mass; recheck priors and Z scores");
        double[][] counts=new double[m][4];double total=0;
        for(int x=0;x<masks;x++)for(int y=0;y<masks;y++){
            double mass=Math.exp(support[x*masks+y]-peak);
            total+=mass;
            for(int j=0;j<m;j++){
                int state=((x>>j)&1)+2*((y>>j)&1);
                counts[j][state]+=mass;
            }
        }
        for(double[] row:counts)for(int j=0;j<4;j++)row[j]/=total;
        return new Result(counts,peak+Math.log(total),support.length);
    }
}
