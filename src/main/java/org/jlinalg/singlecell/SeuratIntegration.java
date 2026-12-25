/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.jlinalg.singlecell.SeuratTransferWeights.*;

/**
 * Two-object LogNormalize integration. All expression matrices have cells in rows
 * and the same features in columns. Reference cells remain unchanged. See Seurat
 * 5.6.0 ReciprocalProject, FindIntegrationMatrix, FindWeights and IntegrateDataC.
 */
public final class SeuratIntegration {
    private SeuratIntegration() {}

    public record Result(double[][] corrected, double[][] corrections, Weights weights) {}
    public record Discovery(Anchor[] anchors, double[][] queryScores, int[] features) {}
    private record Basis(double[][] scores, double[][] projected) {}

    /** Use raw query PC scores for weight.reduction, independently of anchor normalization. */
    public static Discovery discover(double[][] reference, double[][] query, int[] features,
                                     int dims, int kAnchor, int kScore, boolean l2) {
        int width = check(reference,query);
        if (features == null || features.length == 0)
            throw new IllegalArgumentException("Supply shared PCA features");
        boolean[] seen = new boolean[width];
        int count = 0;
        int[] kept = new int[features.length];
        for (int j : features) {
            if (j<0 || j>=width || seen[j])
                throw new IllegalArgumentException("Use distinct in-range feature indices");
            seen[j] = true;
            if (varies(reference,j) && varies(query,j)) kept[count++] = j;
        }
        if (dims<1 || dims>count || dims>=Math.min(reference.length,query.length))
            throw new IllegalArgumentException("Choose positive dims below both cell counts and at most "
                    +count+" shared nonconstant features");
        kept = Arrays.copyOf(kept,count);
        double[][] x = scale(reference,kept);
        double[][] y = scale(query,kept);
        Basis a = pca(x,y,dims);
        Basis b = pca(y,x,dims);
        Anchor[] anchors = SeuratAnchors.reciprocal(a.scores,b.scores,b.projected,a.projected,kAnchor,kScore,l2);
        return new Discovery(anchors,b.scores,kept);
    }

    static boolean varies(double[][] data, int j) {
        for (int i=1;i<data.length;i++) if (data[i][j]!=data[0][j]) return true;
        return false;
    }

    // ScaleData clips only the upper tail. Each object uses its own sample SD.
    static double[][] scale(double[][] x, int[] features) {
        double[][] scaled = new double[x.length][features.length];
        for (int c=0;c<features.length;c++) {
            int j = features[c];
            double mean = 0, ss = 0;
            for (double[] row : x) mean += row[j];
            mean /= x.length;
            for (double[] row : x) {
                double z = row[j]-mean;
                ss += z*z;
            }
            double sd = Math.sqrt(ss/(x.length-1));
            if (!(sd>0 && Double.isFinite(sd)))
                throw new IllegalArgumentException("Invalid scale for feature index "+j);
            for (int i=0;i<x.length;i++) scaled[i][c] = Math.min(10,(x[i][j]-mean)/sd);
        }
        return scaled;
    }

    record Pca(double[][] scores, double[][] loadings) {}

    private static Basis pca(double[][] self, double[][] other, int dims) {
        Pca basis = decompose(self,dims);
        return new Basis(basis.scores,project(other,basis.loadings));
    }

    static Pca decompose(double[][] self, int dims) {
        return decompose(self,dims,true,null);
    }

    static Pca decompose(double[][] self, int dims, boolean center, int[] selected) {
        // prcomp centers again after clipping. ProjectSVD uses the other
        // object's scale.data as supplied, without this second centering.
        double[][] centered = center ? new double[self.length][self[0].length] : self;
        if (center) for (int j=0;j<self[0].length;j++) {
            double sum = 0;
            for (double[] row : self) sum += row[j];
            double mean = sum/self.length;
            for (int i=0;i<self.length;i++) centered[i][j] = self[i][j]-mean;
        }
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(centered,false));
        if (dims>svd.getRank())
            throw new IllegalArgumentException("Reduce --dims to the numerical rank ("+svd.getRank()+") or lower");
        double[] s = svd.getSingularValues();
        boolean[] include = new boolean[s.length];
        if (selected == null) java.util.Arrays.fill(include, 0, dims, true);
        else for (int d : selected) include[d-1] = true;
        double tolerance = Math.ulp(s[0])*Math.max(self.length,self[0].length);
        for (int i=1; i<s.length; i++)
            if (include[i-1] != include[i] && s[i-1]-s[i] <= tolerance)
                throw new IllegalArgumentException("PCA cutoff splits tied components. Select the entire tied block or omit it");
        double[][] loadings = svd.getV().getSubMatrix(0,self[0].length-1,0,dims-1).getData();
        return new Pca(project(centered,loadings),loadings);
    }

    static double[][] project(double[][] x, double[][] v) {
        double[][] z = new double[x.length][v[0].length];
        for (int i=0;i<x.length;i++)
            for (int j=0;j<v.length;j++)
                for (int d=0;d<v[j].length;d++) z[i][d] += x[i][j]*v[j][d];
        return z;
    }

    /** Subtract the sparse weighted sum of anchor differences. Never clip corrected expression. */
    public static Result integrate(double[][] reference, double[][] query, Anchor[] anchors,
                                   Neighbor[][] neighbors, double sdWeight) {
        check(reference,query);
        return correct(reference,query,anchors,neighbors,sdWeight);
    }

    // A previously integrated branch can contain negative expression.
    static Result correct(double[][] reference, double[][] query, Anchor[] anchors,
                          Neighbor[][] neighbors, double sdWeight) {
        int width = reference[0].length;
        if (neighbors==null || neighbors.length!=query.length)
            throw new IllegalArgumentException("Supply one neighbor list for every query cell");
        Weights w = SeuratTransferWeights.weights(reference.length,anchors,neighbors,sdWeight);
        double[][] delta = new double[query.length][width], corrected = new double[query.length][width];
        for (int i=0;i<query.length;i++) {
            for (int p=w.pointers()[i];p<w.pointers()[i+1];p++) {
                Anchor a = anchors[w.rows()[p]];
                double[] x = reference[a.reference()], y = query[a.query()];
                for (int j=0;j<width;j++) delta[i][j] += w.weights()[p]*(y[j]-x[j]);
            }
            for (int j=0;j<width;j++) {
                corrected[i][j] = query[i][j]-delta[i][j];
                if (!Double.isFinite(corrected[i][j]))
                    throw new IllegalArgumentException("Nonfinite integrated expression at query index "+i);
            }
        }
        return new Result(corrected,delta,w);
    }

    private static int check(double[][] reference, double[][] query) {
        if (reference==null || reference.length==0 || reference[0]==null || reference[0].length==0
                || query==null || query.length==0)
            throw new IllegalArgumentException("Supply two nonempty expression matrices");
        int width = reference[0].length;
        for (double[][] m : new double[][][]{reference,query}) {
            for (double[] row : m) {
                if (row==null || row.length!=width)
                    throw new IllegalArgumentException("Use matching expression columns");
                for (double v : row) if (!(v>=0 && Double.isFinite(v)))
                    throw new IllegalArgumentException("Supply finite nonnegative LogNormalize expression");
            }
        }
        return width;
    }
}
