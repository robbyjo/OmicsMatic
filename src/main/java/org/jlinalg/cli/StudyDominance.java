/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** General dominance from a labelled correlation matrix. Each subset R² is solved once. */
final class StudyDominance {
    private StudyDominance() {}

    static void run(Path path, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        List<String> names;
        double[][] data;
        try (var table=open(path)) {
            var headers=table.getHeaderNames();
            int n=headers.size()-1;
            if (n<3 || n>17) throw new IOException("Supply an outcome and 2 to 16 predictors after the row label");
            names=headers.subList(1,n+1);
            data=new double[n][n];
            int i=0;
            for (var r : table) {
                if (i>=n || !field(r,headers.get(0)).equals(names.get(i)))
                    throw new IOException("Row labels must match column labels in order");
                for (int j=0;j<n;j++) {
                    double v=number(field(r,names.get(j)),names.get(j));
                    if (Math.abs(v)>1 || (j==i && v!=1) || (j<i && Math.abs(v-data[j][i])>1e-12))
                        throw new IOException("Supply symmetric correlations with unit diagonal");
                    data[i][j]=j<i ? data[j][i] : v;
                }
                i++;
            }
            if (i!=n) throw new IOException("Supply a complete square correlation matrix");
        }
        var corr=new Array2DRowRealMatrix(data,false);
        if (Arrays.stream(new EigenDecomposition(corr).getRealEigenvalues()).min().orElseThrow()<=1e-10)
            throw new IOException("Supply a positive definite correlation matrix. Check collinear or inconsistent columns");
        int p=names.size()-1;
        double[] r2=new double[1<<p];
        for (int mask=1;mask<r2.length;mask++) {
            int[] ix=new int[Integer.bitCount(mask)];
            for (int j=0,k=0;j<p;j++) if ((mask & (1<<j))!=0) ix[k++]=j+1;
            var r=corr.getSubMatrix(ix,new int[]{0}).getColumnVector(0);
            var fit=new CholeskyDecomposition(corr.getSubMatrix(ix,ix)).getSolver().solve(r);
            r2[mask]=r.dotProduct(fit);
        }
        double full=r2[r2.length-1];
        manifest.put("outcome",names.get(0));
        manifest.put("full_r2",full);
        manifest.put("models",r2.length);
        if (full==0) warnings.add("All outcome correlations are zero. Relative percentages are undefined.");
        double[] contributions=new double[p];
        try (var conditional=VariantScoreAnalysis.output(dir,"conditional.tsv","predictor","other_predictors","subsets","mean_delta_r2")) {
            for (int j=0;j<p;j++) {
                double[] sum=new double[p];
                int[] count=new int[p];
                int bit=1<<j;
                for (int s=0;s<r2.length;s++) if ((s & bit)==0) {
                    int size=Integer.bitCount(s);
                    sum[size]+=r2[s|bit]-r2[s];
                    count[size]++;
                }
                for (int k=0;k<p;k++) {
                    double gain=sum[k]/count[k];
                    contributions[j]+=gain/p;
                    conditional.printRecord(names.get(j+1),k,count[k],gain);
                }
            }
        }
        try (var out=VariantScoreAnalysis.output(dir,"results.tsv","predictor","r2","percent","rank")) {
            for (int j=0;j<p;j++) {
                double r=contributions[j],rank=0.5;
                for (double v : contributions) rank+=v>r ? 1 : v==r ? 0.5 : 0;
                out.printRecord(names.get(j+1),r,full==0 ? "NA" : 100*r/full,rank);
            }
        }
    }
}
