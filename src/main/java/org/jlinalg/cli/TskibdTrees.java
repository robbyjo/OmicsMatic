/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;

/** Marginal trees on the single-root, contiguous sample-tip domain of tskibd 0.0.2. */
final class TskibdTrees {
    @FunctionalInterface
    interface Visitor {
        void visit(TskibdTrees tree, double left, double right, boolean containsSite) throws IOException;
    }

    final TskitTreeSequence.MarginalTables tables;
    final int[] parent, firstChild, nextSibling;
    private final int[] previousSibling, sampleCount;
    final int samples;
    int root;
    private int nonSampleLeaves;

    TskibdTrees(TskitTreeSequence.MarginalTables tables) throws IOException {
        this.tables=tables;
        samples=tables.samples().length;
        if (samples==0) throw new IOException("At least one sample node is required");
        if (tables.length()>0xffffffffL) throw new IOException("The tskibd output uses unsigned 32-bit base-pair coordinates");
        int nodes=tables.times().length;
        parent=absent(nodes);
        firstChild=absent(nodes);
        nextSibling=absent(nodes);
        previousSibling=absent(nodes);
        sampleCount=new int[nodes];
        for (int i=0;i<samples;i++) {
            if (tables.samples()[i]!=i) throw new IOException("Original tskibd requires contiguous sample node IDs starting at zero");
            sampleCount[i]=1;
        }
        for (int p:tables.parent()) if (p<samples)
            throw new IOException("An internal sample has descendants; tskibd requires sampled leaves");
    }

    static int validate(Path input) throws IOException {
        try (var ts=TskitTreeSequence.open(input)) {
            var trees=new TskibdTrees(ts.marginalTables());
            trees.walk((tree,left,right,hasSite)->{});
            return trees.samples;
        }
    }

    private static int[] absent(int length) {
        int[] a=new int[length];
        Arrays.fill(a,-1);
        return a;
    }

    void walk(Visitor visit) throws IOException {
        int in=0,out=0,site=0;
        int[] insertion=tables.insert(),removal=tables.remove();
        double left=0;
        while (left<tables.length()) {
            while (out<removal.length && tables.right()[removal[out]]==left) change(removal[out++],false);
            while (in<insertion.length && tables.left()[insertion[in]]==left) change(insertion[in++],true);
            double end=tables.length();
            if (out<removal.length) end=Math.min(end,tables.right()[removal[out]]);
            if (in<insertion.length) end=Math.min(end,tables.left()[insertion[in]]);
            root=0;
            while (parent[root]>=0) root=parent[root];
            if (sampleCount[root]!=samples) throw new IOException("Multiple sample roots in marginal tree at "+left);
            if (nonSampleLeaves!=0) throw new IOException("Non-sample terminal nodes in the marginal forest at "+left);
            int first=site;
            while (site<tables.sites().length && tables.sites()[site]<end) site++;
            visit.visit(this,left,end,site>first);
            left=end;
        }
    }

    private int unsupportedLeaf(int node) {
        return node>=samples && parent[node]>=0 && firstChild[node]<0 ? 1 : 0;
    }

    private void change(int edge,boolean adding) throws IOException {
        int p=tables.parent()[edge],c=tables.child()[edge];
        if (parent[c]!=(adding?-1:p)) throw new IOException("Inconsistent marginal parent for node "+c);
        nonSampleLeaves-=unsupportedLeaf(p)+unsupportedLeaf(c);
        if (adding) {
            int next=firstChild[p];
            firstChild[p]=c;
            parent[c]=p;
            previousSibling[c]=-1;
            nextSibling[c]=next;
            if (next>=0) previousSibling[next]=c;
        } else {
            int prev=previousSibling[c],next=nextSibling[c];
            if (prev<0) firstChild[p]=next;
            else nextSibling[prev]=next;
            if (next>=0) previousSibling[next]=prev;
            parent[c]=previousSibling[c]=nextSibling[c]=-1;
        }
        nonSampleLeaves+=unsupportedLeaf(p)+unsupportedLeaf(c);
        int change=adding?sampleCount[c]:-sampleCount[c];
        for (int node=p;node>=0;node=parent[node]) sampleCount[node]+=change;
    }
}
