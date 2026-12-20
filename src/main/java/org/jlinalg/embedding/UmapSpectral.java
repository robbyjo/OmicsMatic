/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import java.util.SplittableRandom;
import java.util.concurrent.CancellationException;
import org.netlib.lapack.Dsyev;
import org.netlib.util.intW;

/**
 * Graph-only UMAP spectral initialization, before coordinate scaling and noise.
 * On each sufficiently large component the columns span the first nontrivial
 * modes of I - D^(-1/2) W D^(-1/2). Eigenvector signs are canonicalized, but
 * the basis of a repeated eigenspace need not agree with a different solver.
 *
 * <p>A restarted block Krylov projection uses at most 48 basis vectors. Only
 * that small Rayleigh-Ritz problem is dense. Storage is linear in the graph
 * size for fixed dimension. The component solve stops at an absolute residual
 * norm of 1e-7 per unit vector, or throws after 96 projections. An approximate
 * invariant subspace cannot certify the ordering of unresolved eigenvalue ties.
 */
public final class UmapSpectral {
    private static final int WIDTH = 48, RESTARTS = 96;
    private static final double TOLERANCE = 1e-7;

    private UmapSpectral() {}

    /**
     * @param offsets CSR row pointers, beginning with zero
     * @param columns strictly increasing zero-based column indices within each row
     * @param weights finite positive weights with identical reverse edges and no diagonal
     * @param dimensions 2 or 3
     * @param seed seed for the initial basis and small-component placement
     * @return one unscaled coordinate row per input vertex
     *
     * <p>Components are ordered by their first vertex. Up to 2d components
     * are placed on signed axes. With more components a deterministic grid
     * replaces the feature-centroid layout, since only the graph is available.
     * Tiny components, including isolates, get seeded bounded positions.
     * Distances between disconnected components are arbitrary.
     */
    public static double[][] initialize(int[] offsets, int[] columns, double[] weights,
                                         int dimensions, long seed) {
        require(dimensions==2 || dimensions==3,"UMAP spectral dimensions must be 2 or 3");
        require(offsets!=null && columns!=null && weights!=null && offsets.length>1,
                "Supply a nonempty UMAP graph in CSR format");
        int n = offsets.length-1;
        require(offsets[0]==0 && offsets[n]==columns.length && weights.length==columns.length,
                "Inconsistent UMAP graph array lengths");
        for (int i=0; i<n; i++) require(offsets[i]<=offsets[i+1],"Decreasing UMAP row pointers");

        double[] root = new double[n];
        for (int i=0; i<n; i++) {
            int previous = -1;
            double degree = 0;
            for (int p=offsets[i]; p<offsets[i+1]; p++) {
                int j = columns[p];
                require(j>previous && j<n && j!=i,"UMAP rows must be sorted, unique and loop-free");
                require(weights[p]>0 && Double.isFinite(weights[p]),"Invalid UMAP edge weight");
                degree += weights[p];
                previous = j;
            }
            require(Double.isFinite(degree),"UMAP vertex degree exceeds numerical range");
            root[i] = Math.sqrt(degree);
        }
        double[] normalized = new double[columns.length];
        for (int i=0; i<n; i++) {
            for (int p=offsets[i]; p<offsets[i+1]; p++) {
                int j = columns[p];
                if (j<i) {
                    require(normalized[p]>0,"Missing reverse UMAP edge");
                    continue;
                }
                int reverse = Arrays.binarySearch(columns,offsets[j],offsets[j+1],i);
                require(reverse>=0 && weights[reverse]==weights[p],"UMAP graph must be symmetric");
                double scaled = weights[p] / root[i] / root[j];
                require(scaled>0 && Double.isFinite(scaled),"UMAP normalized weight exceeds numerical range");
                normalized[p] = normalized[reverse] = scaled;
            }
        }

        // One shared BFS queue also records contiguous ranges for all components.
        int[] vertices = new int[n], local = new int[n], starts = new int[n+1];
        Arrays.fill(local,-1);
        int count = 0, end = 0;
        for (int i=0; i<n; i++) {
            if (local[i]>=0) continue;
            int first = end;
            starts[count++] = first;
            vertices[end++] = i;
            local[i] = 0;
            for (int at=first; at<end; at++) {
                int v = vertices[at];
                for (int p=offsets[v]; p<offsets[v+1]; p++) {
                    int j = columns[p];
                    if (local[j]<0) {
                        local[j] = end-first;
                        vertices[end++] = j;
                    }
                }
            }
        }
        starts[count] = end;

        double[][] output = new double[n][dimensions];
        var random = new SplittableRandom(seed);
        int side = Math.max(2,(int)Math.ceil(Math.pow(count,1.0/dimensions)));
        for (int c=0; c<count; c++) {
            checkInterrupted();
            int first = starts[c], size = starts[c+1]-first;
            double[] center = new double[dimensions];
            double radius = 1.0;
            if (count>2*dimensions) {
                radius = 1.0/(side-1);
                int code = c;
                for (int d=0; d<dimensions; d++) {
                    center[d] = 2.0*radius*(code%side)-1;
                    code /= side;
                }
            } else if (count>1) {
                int axes = (count+1)/2;
                center[c%axes] = c<axes ? 1 : -1;
                if (count>2) radius = Math.sqrt(0.5);
            }
            if (size<=dimensions+1 || (count>1 && size<2*dimensions)) {
                for (int i=first; i<first+size; i++)
                    for (int d=0; d<dimensions; d++)
                        output[vertices[i]][d] = center[d]+radius*random.nextDouble(-1,1);
                continue;
            }
            var component = new Component(offsets,columns,normalized,vertices,local,first,size);
            double[][] modes = component.solve(root,dimensions,random);
            double scale = 1;
            if (count>1) {
                double largest = 0;
                for (double[] mode : modes)
                    for (double value : mode) largest = Math.max(largest,Math.abs(value));
                scale = radius/largest;
            }
            for (int i=0; i<size; i++)
                for (int d=0; d<dimensions; d++)
                    output[vertices[first+i]][d] = center[d]+scale*modes[d][i];
        }
        return output;
    }

    private record Component(int[] offsets, int[] columns, double[] normalized,
                             int[] vertices, int[] local, int first, int size) {
        private void multiply(double[] x, double[] result) {
            for (int i=0; i<size; i++) {
                int vertex = vertices[first+i];
                double value = x[i];
                for (int p=offsets[vertex]; p<offsets[vertex+1]; p++)
                    value -= normalized[p]*x[local[columns[p]]];
                result[i] = value;
            }
        }

        private double[][] solve(double[] root, int dimensions, SplittableRandom random) {
            int width = Math.min(WIDTH,size-1);
            int retained = Math.min(width,dimensions+3);
            double[] stationary = new double[size];
            double norm = 0;
            for (int i=0; i<size; i++) {
                stationary[i] = root[vertices[first+i]];
                norm = Math.hypot(norm,stationary[i]);
            }
            for (int i=0; i<size; i++) stationary[i] /= norm;
            double[][] basis = new double[width][size];
            double[][] modes = new double[retained][size];
            double[] temp = new double[size];
            for (int j=0; j<retained; j++) {
                for (int i=0; i<size; i++) basis[j][i] = random.nextDouble(-1,1);
                require(orthogonalize(basis[j],stationary,basis,j),"Degenerate UMAP basis. Try another seed");
            }
            double[] projection = new double[width*width], eigenvalues = new double[width];
            double[] scratch = new double[width*40];
            for (int iteration=0; iteration<RESTARTS; iteration++) {
                int used = retained;
                for (int j=0; j<used; j++) {
                    checkInterrupted();
                    multiply(basis[j],temp);
                    for (int i=0; i<=j; i++) projection[j*width+i] = dot(basis[i],temp);
                    if (used<width && orthogonalize(temp,stationary,basis,used)) {
                        double[] spare = basis[used];
                        basis[used++] = temp;
                        temp = spare;
                    }
                }
                intW info = new intW(0);
                Dsyev.dsyev("V","U",used,projection,0,width,eigenvalues,0,
                        scratch,0,scratch.length,info);
                require(info.val==0,"UMAP projected eigensolver failed. Check edge weights or supply initial coordinates");
                boolean converged = true;
                for (int d=0; d<retained; d++) {
                    double[] mode = modes[d];
                    Arrays.fill(mode,0);
                    for (int j=0; j<used; j++) add(mode,projection[d*width+j],basis[j]);
                    require(orthogonalize(mode,stationary,modes,d),"Degenerate UMAP eigenspace. Check graph weights");
                    if (d>=dimensions) continue;
                    multiply(mode,temp);
                    add(temp,-eigenvalues[d],mode);
                    converged &= dot(temp,temp)<=TOLERANCE*TOLERANCE;
                }
                if (converged) {
                    for (int d=0; d<dimensions; d++) {
                        double[] mode = modes[d];
                        int peak = 0;
                        for (int i=1; i<size; i++)
                            if (Math.abs(mode[i])>Math.abs(mode[peak])) peak = i;
                        if (mode[peak]<0) for (int i=0; i<size; i++) mode[i] = -mode[i];
                    }
                    return Arrays.copyOf(modes,dimensions);
                }
                // Restart from several low Ritz vectors so a close cluster can converge together.
                for (int d=0; d<retained; d++) {
                    double[] spare = basis[d];
                    basis[d] = modes[d];
                    modes[d] = spare;
                }
            }
            throw new IllegalArgumentException("UMAP spectral initialization did not converge in 96 projections. "
                    + "Check graph connectivity or supply initial coordinates");
        }
    }

    private static boolean orthogonalize(double[] x, double[] stationary, double[][] basis, int count) {
        for (int pass=0; pass<2; pass++) {
            add(x,-dot(x,stationary),stationary);
            for (int j=0; j<count; j++) add(x,-dot(x,basis[j]),basis[j]);
        }
        double norm = Math.sqrt(dot(x,x));
        if (norm<=1e-12 || !Double.isFinite(norm)) return false;
        for (int i=0; i<x.length; i++) x[i] /= norm;
        return true;
    }

    private static double dot(double[] a, double[] b) {
        double value = 0;
        for (int i=0; i<a.length; i++) value += a[i]*b[i];
        return value;
    }

    private static void add(double[] x, double coefficient, double[] y) {
        for (int i=0; i<x.length; i++) x[i] += coefficient*y[i];
    }

    private static void checkInterrupted() {
        if (Thread.currentThread().isInterrupted()) throw new CancellationException("UMAP spectral solve interrupted");
    }

    private static void require(boolean condition, String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }
}
