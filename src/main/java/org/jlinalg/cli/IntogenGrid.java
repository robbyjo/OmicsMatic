/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Deterministic grid stage of the v2023 optimizer, with its floating-point simplex. */
final class IntogenGrid {
    record Result(double[] weights, double objective, int evaluated, int tied) {}
    private static final int MASKS = 1 << 7;
    private final int n;
    private final boolean[] positive;
    private final int[] voters, preference, count, offset, ranking;
    private final int[][] edges = new int[MASKS][];
    private final BitSet[] forward, reverse, losses;
    private final BitSet extra;
    private final double[] support = new double[MASKS];
    private final int[] order = new int[MASKS];
    private int used, evaluated, tied;
    private double optimum;
    private double[] best;

    IntogenGrid(Map<String,Map<String,Integer>> ballots, Set<String> census, boolean[] excluded) {
        // Keep the workflow's addition order when comparing nearly equal majorities.
        var names = ballots.keySet().stream().filter(k -> !excluded[IntogenTables.METHODS.indexOf(k)]).toList();
        voters = names.stream().mapToInt(IntogenTables.METHODS::indexOf).toArray();
        var union = new TreeSet<String>();
        for (var name : names) union.addAll(ballots.get(name).keySet());
        var genes = new ArrayList<>(union);
        n = genes.size();
        positive = new boolean[n];
        count = new int[n];
        offset = new int[n];
        ranking = new int[n];
        forward = new BitSet[n];
        reverse = new BitSet[n];
        losses = new BitSet[n];
        extra = new BitSet(n);
        for (int i=0;i<n;i++) {
            positive[i] = census.contains(genes.get(i));
            forward[i] = new BitSet(n);
            reverse[i] = new BitSet(n);
            losses[i] = new BitSet(n);
        }
        // Group candidate pairs by the subset of methods preferring the first gene.
        preference = new int[n*n];
        int[] ranks = new int[n];
        for (int v=0;v<names.size();v++) {
            var ballot = ballots.get(names.get(v));
            for (int i=0;i<n;i++) ranks[i] = ballot.getOrDefault(genes.get(i), Integer.MAX_VALUE);
            for (int i=0;i<n;i++) for (int j=0;j<n;j++)
                if (ranks[i]<ranks[j]) preference[i*n+j] |= 1<<v;
        }
        int[] sizes = new int[MASKS];
        for (int group : preference) sizes[group]++;
        for (int g=1;g<MASKS;g++) if (sizes[g]>0) {
            edges[g] = new int[sizes[g]];
            order[used++] = g;
        }
        for (int p=0;p<preference.length;p++) {
            int group=preference[p];
            if (group!=0) edges[group][--sizes[group]]=p;
        }
    }

    static Result fit(Map<String,Map<String,Integer>> ballots, Set<String> cgc, boolean[] excluded)
            throws IOException {
        int[] active = java.util.stream.IntStream.range(0,excluded.length).filter(i -> !excluded[i]).toArray();
        if (active.length<4)
            throw new IOException("Fewer than four methods passed QC. No feasible v2023 grid weights. Check all seven inputs and census coverage");
        var grid = new IntogenGrid(ballots,cgc,excluded);
        if (grid.n==0) throw new IOException("No eligible nominations after method QC");
        grid.search(active,0,0,new double[excluded.length]);
        if (grid.best==null)
            throw new IOException("No grid candidate has positive census enrichment. Check the census and gene identifiers");
        return new Result(grid.best,grid.optimum,grid.evaluated,grid.tied);
    }

    private void search(int[] active,int i,double sum,double[] weights) {
        int method=active[i];
        if (i<active.length-1) {
            // np.linspace(0,1,21) produces 6*0.05 > 0.3. Preserve this boundary.
            for (int tick=1;tick<=6;tick++) {
                double w=tick*0.05;
                if (w>0.3 || sum+w>1-0.05) break;
                weights[method]=w;
                search(active,i+1,sum+w,weights);
            }
            return;
        }
        double last=1-sum;
        if (last<0.05 || last>0.3) return;
        weights[method]=last;
        evaluated++;
        double value = objective(weights);
        if (value<optimum) {
            best=weights.clone();
            optimum=value;
            tied=1;
        } else if (value==optimum) tied++;
    }

    // Adding a -> b to a transitive closure connects all ancestors of a to all
    // descendants of b. Neither endpoint set can grow during this update.
    private void connect(int a,int b) {
        if (forward[a].get(b)) return;
        BitSet parents=reverse[a], children=forward[b];
        for (int p=parents.nextSetBit(0);p>=0;p=parents.nextSetBit(p+1)) forward[p].or(children);
        for (int c=children.nextSetBit(0);c>=0;c=children.nextSetBit(c+1)) reverse[c].or(parents);
    }

    double objective(double[] weights) {
        for (int i=0;i<n;i++) {
            forward[i].clear(); forward[i].set(i);
            reverse[i].clear(); reverse[i].set(i);
            losses[i].clear();
        }
        for (int g=1;g<(1<<voters.length);g++) {
            int bit=Integer.highestOneBit(g);
            support[g]=support[g^bit]+weights[voters[Integer.numberOfTrailingZeros(bit)]];
        }
        for (int i=1;i<used;i++) {
            int g=order[i],j=i;
            while (j>0 && support[order[j-1]]<support[g]) {order[j]=order[j-1]; j--;}
            order[j]=g;
        }
        // At strength s, reachability means a strongest path of at least s.
        // Count losses only after inserting every edge of equal strength.
        for (int idx=0;idx<used;) {
            double level=support[order[idx]];
            do {
                for (int pair : edges[order[idx]]) {
                    int a=pair/n,b=pair%n;
                    if (level>support[preference[b*n+a]]) connect(a,b);
                }
                idx++;
            } while (idx<used && support[order[idx]]==level);
            for (int i=0;i<n;i++) {
                extra.clear();
                extra.or(reverse[i]);
                extra.andNot(forward[i]);
                losses[i].or(extra);
            }
        }
        // Order by loss count then symbol. Score the first 40 positions at every ballot depth.
        Arrays.fill(count,0);
        for (int i=0;i<n;i++) count[losses[i].cardinality()]++;
        int next=0;
        for (int i=0;i<n;i++) {offset[i]=next; next+=count[i];}
        for (int i=0;i<n;i++) ranking[offset[losses[i].cardinality()]++]=i;
        double area=0;
        int hits=0;
        for (int i=0;i<Math.min(n,40);i++) {
            if (positive[ranking[i]]) hits++;
            area += ((double)hits/(i+1)) * (1.0/(Math.log(i+2)/Math.log(2)));
        }
        return -area;
    }
}
