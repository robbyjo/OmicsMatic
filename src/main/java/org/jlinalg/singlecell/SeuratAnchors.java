/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.*;
import org.jlinalg.singlecell.SeuratTransferWeights.Anchor;
import org.jlinalg.singlecell.SeuratTransferWeights.Neighbor;

/** Single reference and query in shared or reciprocal reductions, with optional CCA filtering.
 * Input indices are zero based. Within-set searches include the cell itself.
 * The order of the returned pairs affects subsequent weighting.
 */
public final class SeuratAnchors {
    private SeuratAnchors() {}

    /** Find mutual neighbors and score shared neighbors in two projected matrices.
     * No PCA or input scaling is fitted. */
    public static Anchor[] find(double[][] reference, double[][] query, int kAnchor, int kScore, boolean l2) {
        return find(reference,query,kAnchor,kScore,l2,null);
    }

    static int[][] highDimensional(double[][] a, double[][] b, int k) {
        return ranks(normalize(a),normalize(b),k);
    }

    static Anchor[] find(double[][] reference, double[][] query, int kAnchor, int kScore,
                         boolean l2, int[][] filter) {
        int width = check(reference);
        if (check(query) != width)
            throw new IllegalArgumentException("Reference and query must use the same reduction");
        int k = Math.max(kAnchor,kScore);
        if (kAnchor < 1 || kScore < 1 || k >= Math.min(reference.length,query.length))
            throw new IllegalArgumentException("Use positive k-anchor and k-score smaller than both cell counts");
        double[][] a = l2 ? normalize(reference) : reference;
        double[][] b = l2 ? normalize(query) : query;
        int[][] aa = ranks(a,a,kScore);
        int[][] bb = ranks(b,b,kScore);
        int[][] ab = ranks(a,b,k);
        int[][] ba = ranks(b,a,k);
        return score(aa,bb,ab,ba,kAnchor,kScore,filter);
    }

    /**
     * Find reciprocal PCA anchors from precomputed cell-by-component scores.
     * Projection rows follow their original cell order. The same component
     * range must be selected in both bases. Within-dataset searches always
     * use the original scores. For cross-search only, l2 divides each axis by
     * the pooled sample SD in that basis (without subtracting the mean) and
     * then normalizes each cell. See Seurat 5.6.0 ReciprocalProject and FindNN.
     */
    public static Anchor[] reciprocal(double[][] ref, double[][] query,
                                      double[][] refInQuery, double[][] queryInRef,
                                      int kAnchor, int kScore, boolean l2) {
        int width = check(ref);
        if (check(query)!=width || check(refInQuery)!=width || check(queryInRef)!=width)
            throw new IllegalArgumentException("Select the same component range in both PCA bases");
        if (ref.length!=refInQuery.length || query.length!=queryInRef.length)
            throw new IllegalArgumentException("Match projection rows to their original cells");
        int k = Math.max(kAnchor,kScore);
        if (kAnchor<1 || kScore<1 || k>=Math.min(ref.length,query.length))
            throw new IllegalArgumentException("Use positive k-anchor and k-score smaller than both cell counts");
        int[][] ab = crossRanks(refInQuery,query,k,l2);
        int[][] ba = crossRanks(queryInRef,ref,k,l2);
        return score(ranks(ref,ref,kScore),ranks(query,query,kScore),ab,ba,kAnchor,kScore,null);
    }

    private static int[][] crossRanks(double[][] projected, double[][] self, int k, boolean l2) {
        if (!l2) return ranks(projected,self,k);
        double[] sd = new double[self[0].length];
        long n = (long)projected.length+self.length;
        for (int j=0;j<sd.length;j++) {
            double sum = 0;
            boolean varies = false;
            for (double[] row : projected) {
                sum += row[j];
                varies |= row[j]!=self[0][j];
            }
            for (double[] row : self) {
                sum += row[j];
                varies |= row[j]!=self[0][j];
            }
            double mean = sum/n;
            double squares = 0;
            for (double[] row : projected) {
                double delta = row[j]-mean;
                squares += delta*delta;
            }
            for (double[] row : self) {
                double delta = row[j]-mean;
                squares += delta*delta;
            }
            sd[j] = Math.sqrt(squares/(n-1));
            if (!varies || !(sd[j]>0) || !Double.isFinite(sd[j]))
                throw new IllegalArgumentException("Undefined pooled SD at component "+(j+1)+". Check projected scores");
        }
        return ranks(scaledRows(projected,sd),scaledRows(self,sd),k);
    }

    private static double[][] scaledRows(double[][] scores, double[] sd) {
        double[][] scaled = new double[scores.length][sd.length];
        for (int i=0;i<scores.length;i++) {
            double squares = 0;
            for (int j=0;j<sd.length;j++) {
                double value = scores[i][j]/sd[j];
                scaled[i][j] = value;
                squares += value*value;
            }
            double norm = Math.sqrt(squares);
            if (!(norm>0) || !Double.isFinite(norm))
                throw new IllegalArgumentException("Undefined L2 norm at cell "+(i+1)+". Check projected scores");
            for (int j=0;j<sd.length;j++) scaled[i][j] /= norm;
        }
        return scaled;
    }

    private static Anchor[] score(int[][] aa, int[][] bb, int[][] ab, int[][] ba,
                                  int kAnchor, int kScore, int[][] filter) {
        int[] inA = new int[aa.length], inB = new int[bb.length];
        int[] allowed = new int[bb.length];
        var pairs = new ArrayList<Pair>();
        for (int i=0;i<aa.length;i++) {
            int stamp = i+1;
            if (filter != null) for (int j : filter[i]) allowed[j] = stamp;
            for (int r=0;r<kScore;r++) {
                inA[aa[i][r]] = stamp;
                inB[ab[i][r]] = stamp;
            }
            // R which(..., arr.ind=TRUE) visits the reverse rank first, then the
            // forward rank. Looping over forward rank alone changes truncation.
            for (int back=0;back<kAnchor;back++) {
                for (int f=0;f<kAnchor;f++) {
                    int j = ab[i][f];
                    if (ba[j][back] != i || (filter != null && allowed[j] != stamp)) continue;
                    int shared = 0;
                    for (int r=0;r<kScore;r++) {
                        if (inA[ba[j][r]] == stamp) shared++;
                        if (inB[bb[j][r]] == stamp) shared++;
                    }
                    pairs.add(new Pair(i,j,shared));
                }
            }
        }
        if (pairs.isEmpty()) throw new IllegalArgumentException("No mutual anchors. Check reduction and ranks");
        int[] sorted = pairs.stream().mapToInt(Pair::shared).sorted().toArray();
        double low = quantile(sorted,0.01), high = quantile(sorted,0.90);
        if (!(high > low)) throw new IllegalArgumentException(
                "Anchor score quantiles coincide. Check shared dimensions, k-score and duplicate cells");
        Anchor[] result = new Anchor[pairs.size()];
        for (int r=0;r<result.length;r++) {
            Pair pair = pairs.get(r);
            double score = (pair.shared-low)/(high-low);
            result[r] = new Anchor(pair.reference,pair.query,Math.min(1,Math.max(0,score)));
        }
        return result;
    }

    /** Exhaustive search against distinct query endpoints. Use the first occurrence
     * to break distance ties, and float distances as in Seurat's Annoy weighting step.
     * Approximate search may choose different candidates. */
    public static Neighbor[][] neighbors(double[][] query, Anchor[] anchors, int kWeight) {
        return neighbors(query,anchors,kWeight,true);
    }

    static Neighbor[][] neighbors(double[][] query, Anchor[] anchors, int kWeight, boolean single) {
        check(query);
        var cells = new LinkedHashSet<Integer>();
        for (Anchor a : anchors) {
            if (a.query()<0 || a.query()>=query.length)
                throw new IllegalArgumentException("Query anchor outside coordinate rows");
            cells.add(a.query());
        }
        if (kWeight < 2 || kWeight > cells.size())
            throw new IllegalArgumentException("Use k-weight from 2 to the number of distinct anchored query cells ("+cells.size()+")");
        int[] ids = cells.stream().mapToInt(Integer::intValue).toArray();
        double[][] endpoints = new double[ids.length][];
        for (int i=0;i<ids.length;i++) endpoints[i] = query[ids[i]];
        var result = new Neighbor[query.length][kWeight];
        for (int i=0;i<query.length;i++) {
            Hit[] hits = nearest(query[i],endpoints,kWeight,single);
            for (int r=0;r<kWeight;r++)
                result[i][r] = new Neighbor(ids[hits[r].index],single
                        ? (float)Math.sqrt(hits[r].squared) : Math.sqrt(hits[r].squared));
        }
        return result;
    }

    private record Pair(int reference, int query, int shared) {}
    private record Hit(int index, double squared) {}
    private static final Comparator<Hit> WORST_FIRST =
            Comparator.comparingDouble(Hit::squared).thenComparingInt(Hit::index).reversed();

    private static int[][] ranks(double[][] from, double[][] to, int k) {
        int[][] rows = new int[from.length][k];
        for (int i=0;i<from.length;i++) {
            Hit[] hits = nearest(from[i],to,k,false);
            for (int j=0;j<k;j++) rows[i][j] = hits[j].index;
        }
        return rows;
    }

    // O(k) extra storage per search. Later equal distances cannot displace
    // an earlier endpoint. Never allocate the pairwise distance matrix.
    private static Hit[] nearest(double[] x, double[][] points, int k, boolean single) {
        var heap = new PriorityQueue<Hit>(k,WORST_FIRST);
        double cutoff = Double.POSITIVE_INFINITY;
        for (int i=0;i<points.length;i++) {
            double[] y = points[i];
            double d = 0;
            for (int j=0;j<x.length && d<cutoff;j++) {
                if (single) {
                    float diff = (float)x[j] - (float)y[j];
                    d = (float)d + diff*diff;
                } else {
                    double diff = x[j]-y[j];
                    d += diff*diff;
                }
            }
            if (!Double.isFinite(d)) throw new IllegalArgumentException("Distance overflow. Check reduction scale");
            if (d >= cutoff) continue;
            if (heap.size()==k) heap.remove();
            heap.add(new Hit(i,d));
            if (heap.size()==k) cutoff = heap.element().squared;
        }
        var result = new Hit[k];
        for (int r=k-1;r>=0;r--) result[r] = heap.remove();
        return result;
    }

    private static int check(double[][] x) {
        if (x==null || x.length==0 || x[0]==null || x[0].length==0)
            throw new IllegalArgumentException("Supply nonempty cell coordinates");
        for (double[] row : x) {
            if (row==null || row.length!=x[0].length) throw new IllegalArgumentException("Inconsistent coordinate dimension");
            for (double v : row) if (!Double.isFinite(v))
                throw new IllegalArgumentException("Coordinates must be finite");
        }
        return x[0].length;
    }

    private static double[][] normalize(double[][] x) {
        double[][] out = new double[x.length][x[0].length];
        for (int i=0;i<x.length;i++) {
            double sum=0;
            for (double v : x[i]) sum += v*v;
            if (!Double.isFinite(sum)) throw new IllegalArgumentException("L2 norm overflow. Check reduction scale");
            double norm = Math.sqrt(sum);
            if (norm>0) for (int j=0;j<x[i].length;j++) out[i][j] = x[i][j]/norm;
        }
        return out;
    }

    // R quantile type 7.
    private static double quantile(int[] sorted,double probability) {
        double index = 1+(sorted.length-1)*probability;
        int i = (int)index;
        double fraction = index-i;
        return fraction==0 ? sorted[i-1] : (1-fraction)*sorted[i-1] + fraction*sorted[i];
    }
}
