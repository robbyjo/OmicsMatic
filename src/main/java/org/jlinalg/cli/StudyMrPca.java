/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import jdistlib.Normal;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Fixed-effect PCA-IVW on the caller's harmonized regional summary statistics. */
final class StudyMrPca {
    private StudyMrPca() {}

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var pin=input(opts,"ld");
        manifest.put("ld_sha256",pin.sha256());
        var ids=new ArrayList<String>();
        var seen=new HashSet<String>();
        var bx=new ArrayList<Double>();
        var by=new ArrayList<Double>();
        var se=new ArrayList<Double>();
        try (var table=open(path,"variant","beta_x","beta_y","se_y")) {
            for (var r : table) {
                String id=field(r,"variant");
                if (!seen.add(id)) throw new IOException("Duplicate variant "+id);
                ids.add(id);
                bx.add(number(field(r,"beta_x"),"beta_x"));
                by.add(number(field(r,"beta_y"),"beta_y"));
                double s=number(field(r,"se_y"),"se_y");
                if (!(s>0)) throw new IOException("Supply positive outcome standard errors");
                se.add(s);
            }
        }
        int n=ids.size();
        if (n<2) throw new IOException("Use at least two variants from one region");
        if (112L*n*n>Runtime.getRuntime().maxMemory()/2)
            throw new IOException("Dense LD and SVD need more heap. Increase -Xmx or check the intended regional selection");
        double[][] ld=new double[n][n];
        try (var table=open(pin.path())) {
            var names=table.getHeaderNames();
            if (names.size()!=n+1 || !names.subList(1,n+1).equals(ids))
                throw new IOException("LD columns must match the summary variants in order after the row-label column");
            int i=0;
            for (var row : table) {
                if (i>=n || !field(row,names.get(0)).equals(ids.get(i)))
                    throw new IOException("LD rows must match the summary variants in order");
                for (int j=0;j<n;j++) {
                    double v=number(field(row,ids.get(j)),"LD correlation");
                    if (Math.abs(v)>1 || (i==j && v!=1) || (j<i && Math.abs(v-ld[j][i])>1e-12))
                        throw new IOException("Use symmetric signed correlations with diagonal one");
                    ld[i][j]=j<i ? ld[j][i] : v;
                }
                i++;
            }
            if (i!=n) throw new IOException("Missing LD rows");
        }
        pin.check();
        if (Arrays.stream(new EigenDecomposition(new Array2DRowRealMatrix(ld,false))
                .getRealEigenvalues()).min().orElseThrow() < -1e-9)
            throw new IOException("LD is not positive semidefinite. Check allele orientation and reference data");
        // prcomp(Phi, scale=FALSE) centers each column. An eigendecomposition of uncentered Phi differs.
        double[][] phi=new double[n][n];
        for (int j=0;j<n;j++) {
            double mean=0;
            for (int i=0;i<n;i++) {
                phi[i][j]=(bx.get(i)/se.get(i))*(bx.get(j)/se.get(j))*ld[i][j];
                mean+=phi[i][j]/n;
                ld[i][j]*=se.get(i)*se.get(j);
                if (!Double.isFinite(mean) || !Double.isFinite(ld[i][j]))
                    throw new IOException("Rescale the summary statistics before constructing the weighted matrix");
            }
            for (int i=0;i<n;i++) phi[i][j]-=mean;
        }
        var svd=new SingularValueDecomposition(new Array2DRowRealMatrix(phi,false));
        double[] d=svd.getSingularValues();
        double total=Arrays.stream(d).map(v->v*v).sum();
        if (!(total>0 && Double.isFinite(total))) throw new IOException("Weighted LD has no stable variation");
        double cumulative=0;
        int k=0;
        try (var pcs=VariantScoreAnalysis.output(dir,"components.tsv","component","variance_fraction","cumulative","selected")) {
            for (int j=0;j<n;j++) {
                boolean selected=cumulative<=0.99;
                if (selected) k++;
                double share=d[j]*d[j]/total;
                cumulative+=share;
                pcs.printRecord(j+1,share,cumulative,selected);
            }
        }
        if (k<n && d[k-1]-d[k]<1e-12*d[0])
            throw new IOException("Tied singular values at the 99% cutoff. Component selection is ambiguous");
        var rotation=svd.getV().getSubMatrix(0,n-1,0,k-1);
        var projection=rotation.transpose();
        var x=projection.operate(new ArrayRealVector(bx.toArray(Double[]::new)));
        var y=projection.operate(new ArrayRealVector(by.toArray(Double[]::new)));
        var cov=projection.multiply(new Array2DRowRealMatrix(ld,false)).multiply(rotation);
        var solver=new SingularValueDecomposition(cov);
        if (!(solver.getConditionNumber()<1e12))
            throw new IOException("Projected covariance is singular or ill-conditioned. Check LD and redundant variants");
        var wx=solver.getSolver().solve(x);
        double precision=x.dotProduct(wx);
        double beta=y.dotProduct(wx)/precision, error=1/Math.sqrt(precision), z=beta/error;
        if (!(precision>0 && Double.isFinite(precision) && Double.isFinite(z)))
            throw new IOException("No stable projected exposure signal. Review LD and effect sizes");
        warnings.add("All supplied variants were used. Check allele alignment, regional and frequency filters, signed LD and instrument assumptions.");
        try (var out=VariantScoreAnalysis.output(dir,"results.tsv","variants","components","beta","se","z","p")) {
            out.printRecord(n,k,beta,error,z,2*Normal.cumulative(-Math.abs(z),0,1,true,false));
        }
    }
}
