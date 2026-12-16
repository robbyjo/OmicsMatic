/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import jdistlib.F;
import jdistlib.T;
import static org.jlinalg.cli.StudyStatsTable.emit;

/** Hard-call variance tests on absolute deviations from within-genotype medians. */
final class StudyVariance {
    private StudyVariance() {}

    private static double[] residuals(StudyStatsTable t, int[] ix) throws IOException {
        var y=new ArrayRealVector(t.slice(0,ix),false);
        int p=t.names().size()-1;
        if (p==1) return y.toArray();
        if (ix.length<=p) throw new IOException("More observations than covariates and intercept are required");
        var x=new Array2DRowRealMatrix(ix.length,p);
        x.setColumnVector(0,new ArrayRealVector(ix.length,1));
        for (int j=1;j<p;j++) {
            double[] values=t.slice(j+1,ix);
            double mean=Arrays.stream(values).average().orElseThrow();
            double norm=0;
            for (int i=0;i<values.length;i++) norm=Math.hypot(norm,values[i]-=mean);
            if (!(norm>0 && Double.isFinite(norm))) throw new IOException("Check adjustment columns for constants and scale");
            for (int i=0;i<values.length;i++) values[i]/=norm;
            x.setColumn(j,values);
        }
        var solver=new QRDecomposition(x,1e-10).getSolver();
        if (!solver.isNonSingular()) throw new IOException("Remove linearly dependent adjustment columns");
        var residual=y.subtract(x.operate(solver.solve(y)));
        if (residual.getNorm()<=1e-12*y.getNorm())
            throw new IOException("No stable residual variation. Check the supplied outcome and covariates");
        return residual.toArray();
    }

    private static double median(double[] a) {
        Arrays.sort(a);
        int j=a.length/2;
        return a.length%2==1 ? a[j] : 0.5*a[j-1]+0.5*a[j];
    }

    static void run(StudyStatsTable t, Path dir, List<String> warnings) throws IOException {
        int tiny=0;
        try (var out=t.writer(dir,"results.tsv","n","bf_f","bf_df1","bf_df2","bf_p","drm_beta","drm_se","drm_t","drm_df","drm_p");
             var summary=t.writer(dir,"genotypes.tsv","genotype","n","median","mean_absolute_deviation")) {
            for (var group : t.groups().entrySet()) {
                var key=group.getKey();
                int[] ix=group.getValue();
                double[] g=t.slice(1,ix), y=residuals(t,ix);
                int n=ix.length;
                int[] counts=new int[3];
                for (double v : g) {
                    if (v!=0 && v!=1 && v!=2)
                        throw new IOException("Use hard calls 0, 1 and 2. Check the counted allele and remove missing values explicitly");
                    counts[(int)v]++;
                }
                var buckets=new double[3][];
                for (int j=0;j<3;j++) {
                    if (counts[j]<2) throw new IOException("Each genotype needs at least two observations. Check group "+key);
                    buckets[j]=new double[counts[j]];
                }
                if (Arrays.stream(counts).min().orElseThrow()<5) tiny++;
                int[] pos=new int[3];
                for (int i=0;i<n;i++) {
                    int k=(int)g[i];
                    buckets[k][pos[k]++]=y[i];
                }
                double[] centers=new double[3], means=new double[3];
                for (int k=0;k<3;k++) centers[k]=median(buckets[k]);
                for (int i=0;i<n;i++) {
                    int k=(int)g[i];
                    y[i]=Math.abs(y[i]-centers[k]);
                    means[k]+=y[i]/counts[k];
                }
                double gbar=Arrays.stream(g).average().orElseThrow();
                double zbar=Arrays.stream(y).average().orElseThrow();
                double between=0,within=0,sxx=0,sxy=0;
                for (int k=0;k<3;k++) {
                    double d=means[k]-zbar;
                    between+=counts[k]*d*d;
                    emit(summary,key,k,counts[k],centers[k],means[k]);
                }
                for (int i=0;i<n;i++) {
                    double x=g[i]-gbar,d=y[i]-means[(int)g[i]];
                    within+=d*d;
                    sxx+=x*x;
                    sxy+=x*(y[i]-zbar);
                }
                double slope=sxy/sxx,sse=0;
                for (int i=0;i<n;i++) {
                    double d=y[i]-zbar-slope*(g[i]-gbar);
                    sse+=d*d;
                }
                double f=(between/2)/(within/(n-3));
                double se=Math.sqrt((sse/(n-2))/sxx), stat=slope/se;
                if (!(within>0 && se>0 && Double.isFinite(f) && Double.isFinite(stat)))
                    throw new IOException("Variance tests undefined. Check for constant deviations or extreme values in group "+key);
                emit(out,key,n,f,2,n-3,F.cumulative(f,2,n-3,false,false),
                        slope,se,stat,n-2,2*T.cumulative(-Math.abs(stat),n-2,true,false));
            }
        }
        if (tiny>0) warnings.add("A genotype group has fewer than five observations in "+tiny+
                " analysis groups. Check sparse counts and calibration before interpreting p-values.");
    }
}
