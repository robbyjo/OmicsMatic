/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.stat.correlation.Covariance;
import org.apache.commons.math3.stat.correlation.KendallsCorrelation;
import jdistlib.Normal;
import jdistlib.T;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.StudyStatsTable.emit;

final class StudyStatsMatrix {
    private StudyStatsMatrix() {}

    static void effective(Path input,Path dir,Map<String,String> opts,List<String> warnings) throws IOException {
        double q=number(opts.getOrDefault("quant","0.995"),"quant");
        if (q<=0 || q>1) throw new IOException("Choose a variance fraction in (0,1]");
        double[][] matrix;
        try (var table=open(input)) {
            var h=table.getHeaderNames();
            int n=h.size()-1;
            if (n<1) throw new IOException("Expected row labels and a square correlation matrix");
            matrix=new double[n][n];
            int i=0;
            for (var r : table) {
                if (i>=n || !field(r,h.get(0)).equals(h.get(i+1)))
                    throw new IOException("Row names must match the column names in order");
                for (int j=0;j<n;j++) {
                    double v=number(field(r,h.get(j+1)),h.get(j+1));
                    if (Math.abs(v)>1+1e-12 || (j==i && Math.abs(v-1)>1e-12) ||
                            (j<i && Math.abs(matrix[j][i]-v)>1e-12))
                        throw new IOException("Supply a symmetric correlation matrix with diagonal 1");
                    matrix[i][j]=v;
                }
                i++;
            }
            if (i!=n) throw new IOException("Incomplete matrix rows");
        }
        double[] eigen=new EigenDecomposition(new Array2DRowRealMatrix(matrix,false)).getRealEigenvalues();
        Arrays.sort(eigen);
        double total=Arrays.stream(eigen).sum();
        if (eigen[0] < -1e-8) warnings.add("Negative eigenvalues detected. Check the input correlations before using the count. No eigenvalues were clipped.");
        int effective=eigen.length;
        double sum=0;
        try (var w=VariantScoreAnalysis.output(dir,"spectrum.tsv","component","eigenvalue","cumulative")) {
            for (int i=0;i<eigen.length;i++) {
                double value=eigen[eigen.length-1-i];
                sum+=value;
                double fraction=(i+1==eigen.length) ? 1 : sum/total;
                if (fraction>=q) effective=Math.min(effective,i+1);
                w.printRecord(i+1,value,fraction);
            }
        }
        try (var w=VariantScoreAnalysis.output(dir,"results.tsv","traits","quant","effective_tests")) {
            w.printRecord(eigen.length,q,effective);
        }
    }

    static RealMatrix inverse(RealMatrix matrix,List<String> warnings,List<String> key) {
        var lu=new LUDecomposition(matrix,Double.MIN_VALUE);
        if (lu.getDeterminant()>=Math.ulp(1.0)) return lu.getSolver().getInverse();
        warnings.add("Small covariance determinant for "+key+". Used the Moore-Penrose inverse. Check rank and scaling before interpreting results.");
        var svd=new SingularValueDecomposition(matrix);
        double[] d=svd.getSingularValues();
        double tol=Math.sqrt(Math.ulp(1.0))*d[0];
        for (int j=0;j<d.length;j++) d[j]=d[j]>tol ? 1/d[j] : 0;
        return svd.getV().multiply(MatrixUtils.createRealDiagonalMatrix(d)).multiply(svd.getUT());
    }

    static void partial(StudyStatsTable t,Path dir,List<String> warnings) throws IOException {
        int p=t.names().size(), undefined=0;
        if (p<2) throw new IOException("Choose at least two numeric columns");
        String method=t.options().getOrDefault("method","pearson");
        if (!Set.of("pearson","spearman","kendall").contains(method))
            throw new IOException("Choose pearson, spearman or kendall");
        try (var w=t.writer(dir,"results.tsv","x","y","method","n","given","estimate","statistic","p")) {
            for (var g : t.groups().entrySet()) {
                int n=g.getValue().length,df=n-p;
                if (n<2) throw new IOException("Insufficient observations for "+g.getKey());
                var x=new Array2DRowRealMatrix(n,p);
                for (int c=0;c<p;c++) {
                    double[] col=t.slice(c,g.getValue());
                    if (method.equals("spearman")) col=StudyStatsTests.ranks(col,"average");
                    x.setColumn(c,col);
                }
                boolean kendall=method.equals("kendall");
                RealMatrix cov=kendall ? new KendallsCorrelation(x).getCorrelationMatrix()
                        : new Covariance(x).getCovarianceMatrix();
                if (kendall) {
                    // R cov(...,method="kendall") uses unnormalized signed pair counts.
                    double[] scale=new double[p];
                    for (int c=0;c<p;c++) {
                        var counts=new HashMap<Double,Integer>();
                        long pairs=0;
                        for (double v : x.getColumn(c)) pairs+=counts.merge(v,1,Integer::sum)-1;
                        scale[c]=Math.sqrt((double)n*(n-1)-2.0*pairs);
                        if (scale[c]==0) throw new IOException("Constant Kendall column "+t.names().get(c));
                    }
                    RealMatrix s=MatrixUtils.createRealDiagonalMatrix(scale);
                    cov=s.multiply(cov).multiply(s);
                }
                var precision=inverse(cov,warnings,g.getKey());
                for (int i=0;i<p;i++) for (int j=i+1;j<p;j++) {
                    double a=precision.getEntry(i,i),b=precision.getEntry(j,j);
                    double r=a>0 && b>0 ? -precision.getEntry(i,j)/(Math.sqrt(a)*Math.sqrt(b)) : Double.NaN;
                    double z=Double.NaN,prob=Double.NaN;
                    if (Double.isFinite(r) && Math.abs(r)<=1 && df>0) {
                        if (kendall) {
                            double m=df+2.0;
                            z=r/Math.sqrt(2*(2*m+5)/(9*m*(m-1)));
                            prob=2*Normal.cumulative(-Math.abs(z),0,1,true,false);
                        } else {
                            z=r*Math.sqrt(df/(1-r*r));
                            prob=2*T.cumulative(-Math.abs(z),df,true,false);
                        }
                    } else undefined++;
                    emit(w,g.getKey(),t.names().get(i),t.names().get(j),method,n,p-2,
                            Double.isNaN(r)?"NA":r,Double.isNaN(z)?"NA":z,Double.isNaN(prob)?"NA":prob);
                }
            }
        }
        if (undefined>0) warnings.add(undefined+" tests have insufficient degrees of freedom or undefined correlations. Review constant columns and sample sizes.");
    }
}
