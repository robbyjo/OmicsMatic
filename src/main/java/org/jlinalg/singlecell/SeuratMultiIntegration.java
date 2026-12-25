/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.io.IOException;
import java.util.*;
import org.jlinalg.singlecell.SeuratTransferWeights.*;
import static org.jlinalg.singlecell.SeuratIntegration.*;

/**
 * Multi-object Seurat 5.6.0 LogNormalize and prepared SCT integration. Each object is cells by
 * genes. Global cell indices run from zero in original dataset and row order.
 * Anchors use those indices and point from the earlier dataset to the later.
 * The tree uses R hclust indices. Step numbers are one based.
 */
public final class SeuratMultiIntegration {
    private SeuratMultiIntegration() {}

    public record Settings(int dims, int kAnchor, int kScore, boolean l2,
                           int kWeight, double sdWeight, boolean preserveOrder) {}
    /** Zero reference indicates recursive merging. Positive references are one-based. */
    public record Profile(boolean sct, boolean cca, int reference, int kFilter, int maxFeatures) {
        public Profile {
            if (reference < 0 || kFilter < 0 || maxFeatures < 1 || (!cca && kFilter != 0) || (cca && !sct))
                throw new IllegalArgumentException("Choose a valid reference and enable CCA filtering only for SCT CCA");
        }
        public static Profile logNormalize() { return new Profile(false,false,0,0,200); }
    }
    public record Result(double[][] integrated, Anchor[] anchors, int[][] pairCounts,
                         int[][] proposed, int[][] tree, int[] features) {}
    public record Step(int number, int[] reference, int[] query, Anchor[] localAnchors,
                       Neighbor[][] neighbors, Weights weights, int[] features) {}

    /** Optional per-merge external ranks. Endpoints are local indices into query. */
    @FunctionalInterface public interface Ranks {
        Neighbor[][] read(int step, int[] query, int k) throws IOException;
    }
    /** Consume each step before its weight matrix is discarded. Treat all arrays as read-only. */
    @FunctionalInterface public interface Audit {
        void accept(Step step) throws IOException;
    }

    private record Group(int[] cells, double[][] expression) {}

    private static int[] validate(double[][][] data, int[] selected, boolean sct) {
        if (data==null || data.length<2 || data[0]==null || data[0].length==0 || data[0][0]==null)
            throw new IllegalArgumentException("Supply at least two nonempty matrices");
        int genes=data[0][0].length;
        int[] offsets=new int[data.length+1];
        for (int i=0;i<data.length;i++) {
            if (data[i]==null || data[i].length==0 || data[i].length>Integer.MAX_VALUE-8-offsets[i])
                throw new IllegalArgumentException("Check cell count in dataset "+(i+1));
            offsets[i+1]=offsets[i]+data[i].length;
            for (double[] row : data[i]) {
                if (row==null || row.length!=genes || genes==0)
                    throw new IllegalArgumentException("Match gene columns in dataset "+(i+1));
                for (double v : row) if (!Double.isFinite(v) || (!sct && v<0))
                    throw new IllegalArgumentException((sct ? "Use finite SCT residuals in dataset " : "Use finite nonnegative LogNormalize expression in dataset ")+(i+1));
            }
        }
        if (selected==null || selected.length==0)
            throw new IllegalArgumentException("Choose at least one feature");
        boolean[] seen=new boolean[genes];
        for (int j : selected) {
            if (j<0 || j>=genes || seen[j]) throw new IllegalArgumentException("Supply distinct valid feature indices");
            seen[j]=true;
        }
        return offsets;
    }

    private static Anchor[] discover(double[][][] data, int[] offsets, int[] features, Settings s, Profile profile) {
        int n=data.length;
        double[][][] scaled=new double[n][][];
        Pca[] basis=new Pca[n];
        for (int i=0;i<n;i++) {
            if (s.dims<1 || s.dims>features.length || s.dims>=data[i].length)
                throw new IllegalArgumentException("Reduce --dims to the shared variable features and below every cell count");
            scaled[i]=profile.sct ? SeuratSctIntegration.panel(data[i],features,false) : scale(data[i],features);
            if (!profile.cca) basis[i]=decompose(scaled[i],s.dims);
        }
        // expand.grid with the first index varying fastest. Within each pair
        // both projections use the two original, independently scaled layers.
        var all=new ArrayList<Anchor>();
        for (int j=1;j<n;j++) for (int i=0;i<j;i++) {
            if (profile.reference>0 && profile.reference!=i+1 && profile.reference!=j+1) continue;
            try {
                var pairs=profile.cca ? SeuratSctIntegration.cca(scaled[i],scaled[j],s,profile.kFilter,profile.maxFeatures)
                        : SeuratAnchors.reciprocal(basis[i].scores(),basis[j].scores(),
                        project(scaled[i],basis[j].loadings()),project(scaled[j],basis[i].loadings()),
                        s.kAnchor,s.kScore,s.l2);
                for (Anchor a : pairs)
                    all.add(new Anchor(offsets[i]+a.reference(),offsets[j]+a.query(),a.score()));
            } catch (IllegalArgumentException ex) {
                throw new IllegalArgumentException("Datasets "+(i+1)+" and "+(j+1)+". "+ex.getMessage(),ex);
            }
        }
        return all.toArray(Anchor[]::new);
    }

    private static int[][] counts(int[] offsets, Anchor[] pairs) {
        int n=offsets.length-1;
        int[] owner=new int[offsets[n]];
        for (int i=0;i<n;i++) Arrays.fill(owner,offsets[i],offsets[i+1],i);
        int[][] counts=new int[n][n];
        var unique=new HashSet<Long>();
        for (Anchor a : pairs) {
            if (a==null || a.reference()<0 || a.query()>=owner.length || a.reference()>=a.query()
                    || owner[a.reference()]>=owner[a.query()] || !(a.score()>=0 && a.score()<=1))
                throw new IllegalArgumentException("Use forward cross-dataset anchors with scores in [0,1]");
            if (!unique.add(((long)a.reference()<<32) | a.query()))
                throw new IllegalArgumentException("Repeated anchor pair");
            int i=owner[a.reference()], j=owner[a.query()];
            counts[j][i]=++counts[i][j];
        }
        return counts;
    }

    // The original anchors are concatenated with a reversed copy, then
    // filtered for this reference and query. Preserve order in both passes.
    private static Anchor[] filter(Anchor[] anchors, int[] left, int[] right, int total) {
        int[] index=new int[total];
        for (int i=0;i<left.length;i++) index[left[i]]=i+1;
        for (int i=0;i<right.length;i++) index[right[i]]=-(i+1);
        var subset=new ArrayList<Anchor>();
        for (Anchor a : anchors) if (index[a.reference()]>0 && index[a.query()]<0)
            subset.add(new Anchor(index[a.reference()]-1,-index[a.query()]-1,a.score()));
        for (Anchor a : anchors) if (index[a.query()]>0 && index[a.reference()]<0)
            subset.add(new Anchor(index[a.query()]-1,-index[a.reference()]-1,a.score()));
        return subset.toArray(Anchor[]::new);
    }

    private static Group merge(Group ref, Group q, Anchor[] pairs, int total, int[] features,
                               Settings s, int step, Ranks ranks, Audit audit, boolean sct) throws IOException {
        Anchor[] local=filter(pairs,ref.cells,q.cells,total);
        int k=Math.min(s.kWeight,local.length);
        if (k<2 || (long)k*q.cells.length>Integer.MAX_VALUE-8L)
            throw new IllegalArgumentException("Check --k-weight and cross-branch anchors ("+local.length+")");
        int n=ref.cells.length;
        int[] cells=Arrays.copyOf(ref.cells,n+q.cells.length);
        System.arraycopy(q.cells,0,cells,n,q.cells.length);
        double[][] rows=Arrays.copyOf(ref.expression,cells.length);
        System.arraycopy(q.expression,0,rows,n,q.cells.length);
        Neighbor[][] neighbors;
        int[] kept;
        if (ranks==null) {
            // RunIntegration recomputes PCA on both branches at each step.
            // The query can itself contain previously corrected cells.
            kept=Arrays.stream(features).filter(j->varies(rows,j)).toArray();
            if (s.dims<1 || s.dims>kept.length || s.dims>=rows.length)
                throw new IllegalArgumentException("Check --dims against joint variable features and cell count");
            var pcs=decompose(sct ? SeuratSctIntegration.panel(rows,kept,true) : scale(rows,kept),s.dims);
            double[][] queryScores=Arrays.copyOfRange(pcs.scores(),n,rows.length);
            neighbors=SeuratAnchors.neighbors(queryScores,local,k,false);
        } else {
            kept=new int[0];
            neighbors=ranks.read(step,q.cells,k);
            if (neighbors==null || neighbors.length!=q.cells.length ||
                    neighbors[0]==null || neighbors[0].length!=k)
                throw new IllegalArgumentException("Check supplied query ranks and --k-weight");
        }
        var corrected=correct(ref.expression,q.expression,local,neighbors,s.sdWeight);
        if (audit!=null) audit.accept(new Step(step,ref.cells,q.cells,local,neighbors,corrected.weights(),kept));
        System.arraycopy(corrected.corrected(),0,rows,n,q.cells.length);
        return new Group(cells,rows);
    }

    /** Supply null pairs or tree for discovery. Ranks require supplied pairs and an ordered tree. */
    public static Result integrate(double[][][] data, int[] selected, Settings settings,
                                   Anchor[] supplied, int[][] tree, Ranks ranks, Audit audit) throws IOException {
        return integrate(data,selected,settings,supplied,tree,ranks,audit,Profile.logNormalize());
    }

    /** A fixed reference is never updated by a query. Its mapping schedule is not a binary tree. */
    public static Result integrate(double[][][] data, int[] selected, Settings settings,
                                   Anchor[] supplied, int[][] tree, Ranks ranks, Audit audit,
                                   Profile profile) throws IOException {
        Objects.requireNonNull(profile,"profile");
        int[] offsets=validate(data,selected,profile.sct);
        if (profile.reference>data.length || (profile.reference>0 && tree!=null))
            throw new IllegalArgumentException("Choose a reference in the dataset list and omit --tree");
        if (profile.cca && supplied!=null)
            throw new IllegalArgumentException("Omit CCA discovery settings with external anchors");
        if (settings==null || settings.kWeight<2 || !(settings.sdWeight>0 && Double.isFinite(settings.sdWeight)))
            throw new IllegalArgumentException("Use k-weight of at least 2 and positive finite sd-weight");
        if (ranks!=null && (supplied==null || (profile.reference==0 && (tree==null || !settings.preserveOrder))))
            throw new IllegalArgumentException("Use supplied anchors, an ordered tree and --preserve-order true for rank replay");
        int n=data.length, total=offsets[n];
        int[] features=supplied==null ? Arrays.stream(selected)
                .filter(j->Arrays.stream(data).allMatch(x->varies(x,j))).toArray() : selected.clone();
        Anchor[] pairs=supplied==null ? discover(data,offsets,features,settings,profile) : supplied.clone();
        int[][] counts=counts(offsets,pairs);
        int[] sizes=new int[n];
        var groups=new HashMap<Integer,Group>();
        for (int i=0;i<n;i++) {
            sizes[i]=data[i].length;
            int[] ids=java.util.stream.IntStream.range(offsets[i],offsets[i+1]).toArray();
            groups.put(-i-1,new Group(ids,data[i]));
        }
        if (profile.reference>0) {
            int ref=profile.reference;
            for (int i=0;i<n;i++) for (int j=0;j<i;j++)
                if (i+1!=ref && j+1!=ref && counts[i][j]!=0)
                    throw new IllegalArgumentException("Do not supply query-query anchors with a fixed reference");
            int[][] plan=new int[n-1][2];
            double[][] result=new double[total][];
            Group fixed=groups.get(-ref);
            for (int i=0;i<fixed.cells.length;i++) result[fixed.cells[i]]=fixed.expression[i].clone();
            int step=0;
            for (int i=1;i<=n;i++) if (i!=ref) {
                plan[step++]=new int[]{-ref,-i};
                Group query=groups.get(-i);
                try {
                    Group mapped=merge(fixed,query,pairs,total,features,settings,step,ranks,audit,profile.sct);
                    for (int j=0;j<query.cells.length;j++)
                        result[query.cells[j]]=mapped.expression[fixed.cells.length+j];
                } catch (IllegalArgumentException ex) {
                    throw new IllegalArgumentException("Reference "+ref+", query "+i+". "+ex.getMessage(),ex);
                }
            }
            return new Result(result,pairs,counts,plan,plan,features);
        }
        int[][] proposed=tree==null ? SeuratMergeTree.infer(sizes,counts) : tree;
        int[][] oriented=SeuratMergeTree.orient(sizes,proposed,settings.preserveOrder);
        for (int i=0;i<oriented.length;i++) {
            int left=oriented[i][0], right=oriented[i][1];
            try {
                groups.put(i+1,merge(groups.remove(left),groups.remove(right),pairs,total,features,
                        settings,i+1,ranks,audit,profile.sct));
            } catch (IllegalArgumentException ex) {
                throw new IllegalArgumentException("Merge "+(i+1)+" ("+left+", "+right+"). "+ex.getMessage(),ex);
            }
        }
        Group last=groups.get(n-1);
        double[][] result=new double[total][];
        for (int i=0;i<total;i++) result[last.cells[i]]=last.expression[i].clone();
        return new Result(result,pairs,counts,proposed,oriented,features);
    }
}
