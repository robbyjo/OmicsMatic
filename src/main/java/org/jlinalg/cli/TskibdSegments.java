/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;

/** Pairwise MRCA tracts with the sampled-tree and strict-length rules of tskibd 0.0.2. */
final class TskibdSegments {
    private final TskibdTrees trees;
    private final long window;
    private final TskibdRate rate;
    private final double minimum;
    private final BufferedWriter output;
    private final int[] stack, order, first, past, leaves, previous, current;
    private final long[] start;
    private final double[] startCm;
    private final boolean[] carriesMutation, mutationNode, tractMutation;
    private final String[] printedTime;
    private long lastEnd;
    long visited, totalTrees, gridTrees, siteOnlyTrees, segments, initialPlaceholderRows;
    boolean fractional;

    TskibdSegments(TskibdTrees trees,TskibdRate rate,long window,double minimum,BufferedWriter output) throws IOException {
        this.trees=trees;
        this.rate=rate;
        this.window=window;
        this.minimum=minimum;
        this.output=output;
        int nodes=trees.tables.times().length;
        long pairs=(long)trees.samples*(trees.samples-1)/2;
        Runtime runtime=Runtime.getRuntime();
        long available=runtime.maxMemory()-(runtime.totalMemory()-runtime.freeMemory());
        if (pairs>Integer.MAX_VALUE-8 || 25*pairs+30L*nodes>available*0.9)
            throw new IOException("Insufficient Java heap for "+pairs+" haplotype pairs and "+nodes+" nodes; increase -Xmx or use a smaller sample panel");
        previous=new int[(int)pairs];
        current=new int[(int)pairs];
        start=new long[(int)pairs];
        startCm=new double[(int)pairs];
        java.util.Arrays.fill(startCm,rate.toCm(0));
        tractMutation=new boolean[(int)pairs];
        stack=new int[nodes];
        order=new int[nodes];
        first=new int[nodes];
        past=new int[nodes];
        leaves=new int[trees.samples];
        carriesMutation=new boolean[nodes];
        mutationNode=new boolean[nodes];
        for (int node:trees.tables.mutationNodes()) mutationNode[node]=true;
        printedTime=new String[nodes];
    }

    void extract() throws IOException {
        output.write("Id1\tId2\tStart\tEnd\tAncestor\tTmrca\tHasMutation\n");
        trees.walk((tree,left,right,site)->{
            totalTrees++;
            long l=Math.round(left),r=Math.round(right);
            fractional|=(long)left!=left || (long)right!=right;
            long multiple=r/window*window;
            boolean grid=r!=multiple && l<=multiple;
            if (!grid && !site) return;
            if (grid) gridTrees++;
            else siteOnlyTrees++;
            setMrcas(site);
            long nextStart=(long)left;
            double nextCm=rate.toCm(nextStart);
            for (int hi=1,pair=0;hi<trees.samples;hi++) {
                for (int lo=0;lo<hi;lo++,pair++) {
                    int m=current[pair];
                    if (previous[pair]!=m) {
                        if (nextCm-startCm[pair]>minimum) {
                            emit(hi,lo,pair,nextStart);
                            if (visited==0) initialPlaceholderRows++;
                        }
                        previous[pair]=m;
                        start[pair]=nextStart;
                        startCm[pair]=nextCm;
                        tractMutation[pair]=false;
                    }
                    tractMutation[pair]|=site && carriesMutation[m];
                }
            }
            visited++;
            lastEnd=(long)right;
        });
        double lastCm=rate.toCm(lastEnd);
        for (int hi=1,pair=0;hi<trees.samples;hi++) {
            for (int lo=0;lo<hi;lo++,pair++)
                if (lastCm-startCm[pair]>minimum) emit(hi,lo,pair,lastEnd);
        }
    }

    private void setMrcas(boolean site) {
        int stackSize=0,orderSize=0,leafCount=0;
        stack[stackSize++]=trees.root;
        while (stackSize>0) {
            int u=stack[--stackSize];
            order[orderSize++]=u;
            if (site) carriesMutation[u]=mutationNode[u] || (trees.parent[u]>=0 && carriesMutation[trees.parent[u]]);
            if (u<trees.samples) {
                first[u]=leafCount;
                leaves[leafCount++]=u;
                past[u]=leafCount;
            }
            for (int c=trees.firstChild[u];c>=0;c=trees.nextSibling[c]) stack[stackSize++]=c;
        }
        // Each child occupies a consecutive range in the depth-first leaf order.
        // Each pair crosses two different children at exactly one ancestor.
        for (int i=orderSize-1;i>=0;i--) {
            int u=order[i];
            if (u<trees.samples) continue;
            first[u]=leafCount;
            past[u]=0;
            for (int c=trees.firstChild[u];c>=0;c=trees.nextSibling[c]) {
                first[u]=Math.min(first[u],first[c]);
                past[u]=Math.max(past[u],past[c]);
                for (int d=trees.nextSibling[c];d>=0;d=trees.nextSibling[d])
                    for (int a=first[c];a<past[c];a++)
                        for (int b=first[d];b<past[d];b++) {
                            int hi=Math.max(leaves[a],leaves[b]),lo=Math.min(leaves[a],leaves[b]);
                            current[(int)((long)hi*(hi-1)/2+lo)]=u;
                        }
            }
        }
    }

    private void emit(int hi,int lo,int pair,long end) throws IOException {
        int ancestor=previous[pair];
        if (printedTime[ancestor]==null) printedTime[ancestor]=formatTime(trees.tables.times()[ancestor]);
        output.write(hi+"\t"+lo+"\t"+start[pair]+"\t"+end+"\t"+ancestor+"\t"+printedTime[ancestor]+"\t"+(tractMutation[pair]?1:0)+"\n");
        segments++;
    }

    /** C++ defaultfloat output, six significant digits and round-to-nearest-even. */
    static String formatTime(double value) {
        if (value==0) return Double.doubleToRawLongBits(value)<0?"-0":"0";
        var rounded=new BigDecimal(value).round(new MathContext(6,RoundingMode.HALF_EVEN)).stripTrailingZeros();
        int exponent=rounded.precision()-rounded.scale()-1;
        if (exponent>=-4 && exponent<6) return rounded.toPlainString();
        int abs=Math.abs(exponent);
        return rounded.movePointLeft(exponent).stripTrailingZeros().toPlainString()+"e"+(exponent<0?"-":"+")+(abs<10?"0":"")+abs;
    }
}
