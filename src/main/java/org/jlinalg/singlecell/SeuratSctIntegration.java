/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.Comparator;
import java.util.LinkedHashSet;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.jlinalg.singlecell.SeuratTransferWeights.Anchor;

/** Prepared SCT residuals, multi-object weighting space and Seurat's diagonal CCA. */
public final class SeuratSctIntegration {
    private SeuratSctIntegration() {}

    /** Select in panel order. Only integration weights and the final scale.data use recentering. */
    static double[][] panel(double[][] data, int[] indices, boolean recenter) {
        double[][] values = new double[data.length][indices.length];
        for (int j=0; j<indices.length; j++) {
            int gene = indices[j];
            double mean = 0;
            if (recenter) {
                for (double[] row : data) mean += row[gene];
                mean /= data.length;
                if (!Double.isFinite(mean)) throw new IllegalArgumentException("Nonfinite SCT feature mean");
            }
            for (int i=0; i<data.length; i++) {
                double x = data[i][gene] - mean;
                if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite SCT residual");
                values[i][j] = recenter ? Math.min(10, x) : x;
            }
        }
        return values;
    }

    /** Seurat integrated scale.data, cells by genes. Preserve the uncentered data layer. */
    public static double[][] scaleData(double[][] integrated) {
        if (integrated == null || integrated.length == 0 || integrated[0] == null || integrated[0].length == 0)
            throw new IllegalArgumentException("Supply a nonempty SCT matrix");
        int size = integrated[0].length;
        for (double[] row : integrated) if (row == null || row.length != size)
            throw new IllegalArgumentException("Match SCT feature counts");
        return panel(integrated, java.util.stream.IntStream.range(0,size).toArray(), true);
    }

    // Standardize each cell across selected genes before the cell-by-cell cross product.
    private static Array2DRowRealMatrix standardized(double[][] x) {
        double[][] out = new double[x.length][x[0].length];
        for (int i=0; i<x.length; i++) {
            double mean = 0, ss = 0;
            for (double v : x[i]) mean += v;
            mean /= x[i].length;
            for (int j=0; j<x[i].length; j++) {
                double d = x[i][j] - mean;
                ss += d*d;
                out[i][j] = d;
            }
            double sd = Math.sqrt(ss/(x[i].length - 1));
            if (!(sd > 0 && Double.isFinite(sd)))
                throw new IllegalArgumentException("CCA cannot standardize cell " + (i+1) + ". Check panel variation");
            for (int j=0; j<x[i].length; j++) out[i][j] /= sd;
        }
        return new Array2DRowRealMatrix(out,false);
    }

    static Anchor[] cca(double[][] x, double[][] y, SeuratMultiIntegration.Settings settings,
                        int kFilter, int maxFeatures) {
        int d = settings.dims();
        long product = (long)x.length * y.length;
        if (product > Integer.MAX_VALUE - 8 || 64L * product > Runtime.getRuntime().maxMemory())
            throw new IllegalArgumentException("Dense CCA exceeds the heap budget. Supply precomputed anchors or reduce the panel");
        var svd = new SingularValueDecomposition(standardized(x).multiply(standardized(y).transpose()));
        if (d > svd.getRank())
            throw new IllegalArgumentException("Reduce --dims to the CCA rank (" + svd.getRank() + ") or lower");
        double[] s = svd.getSingularValues();
        if (d<s.length && s[d-1]-s[d] <= Math.ulp(s[0])*Math.max(x.length,y.length))
            throw new IllegalArgumentException("CCA cutoff splits tied components. Choose a different --dims");
        double[][] a = svd.getU().getSubMatrix(0,x.length-1,0,d-1).getData();
        double[][] b = svd.getV().getSubMatrix(0,y.length-1,0,d-1).getData();
        for (int j=0; j<d; j++) if (a[0][j]<0) {
            for (double[] row : a) row[j] = -row[j];
            for (double[] row : b) row[j] = -row[j];
        }
        int[][] filter = null;
        if (kFilter > 0 && kFilter <= Math.min(x.length,y.length)) {
            int[] genes = topFeatures(x,y,a,b,maxFeatures);
            filter = SeuratAnchors.highDimensional(panel(x,genes,false), panel(y,genes,false), kFilter);
        }
        return SeuratAnchors.find(a,b,settings.kAnchor(),settings.kScore(),settings.l2(),filter);
    }

    // ProjectDim multiplies original scale.data by unnormalized canonical vectors.
    // TopDimFeatures takes the largest balanced union strictly below its feature budget.
    private static int[] topFeatures(double[][] x, double[][] y, double[][] a, double[][] b, int max) {
        int genes = x[0].length, dims = a[0].length;
        Integer[][] ranks = new Integer[dims][genes];
        int[] strongest = new int[dims];
        for (int d=0; d<dims; d++) {
            double[] loading = new double[genes];
            for (int g=0; g<genes; g++) {
                for (int i=0; i<x.length; i++) loading[g] += x[i][g]*a[i][d];
                for (int i=0; i<y.length; i++) loading[g] += y[i][g]*b[i][d];
                if (Math.abs(loading[g]) >= Math.abs(loading[strongest[d]])) strongest[d] = g;
                ranks[d][g] = g;
            }
            Arrays.sort(ranks[d], Comparator.comparingDouble((Integer g) -> loading[g]).reversed());
        }
        int[] best = {};
        for (int count=1; count<=Math.min(100,genes); count++) {
            var indices = new LinkedHashSet<Integer>();
            int perEnd = (int)Math.rint(count/2.0);
            for (int d=0; d<dims; d++) {
                if (count == 1) indices.add(strongest[d]);
                for (int i=0; i<perEnd; i++) indices.add(ranks[d][i]);
                for (int i=0; i<perEnd; i++) indices.add(ranks[d][genes-1-i]);
            }
            if (indices.size() >= Math.max(2*dims,max)) break;
            if (indices.size() > best.length) best = indices.stream().mapToInt(Integer::intValue).toArray();
        }
        if (best.length==0 || best.length==2)
            throw new IllegalArgumentException("CCA filtering has an empty or ambiguous panel. Check dimensions and max-features");
        return best;
    }
}
