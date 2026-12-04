/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import jdistlib.Binomial;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Binary co-expression doublet scores for one sample, following scds 1.18.0. */
public final class ScdsCxds {
    public record Result(double[] scores, int[] genes, int[] detected) {}

    public static Result score(Path canonicalMatrix, int genes, int cells, int top, double threshold) throws IOException {
        if (top < 1 || top > genes || cells < 1 || !Double.isFinite(threshold))
            throw new IOException("Invalid CXDS dimensions, feature count or threshold");
        int[] counts = new int[genes];
        if (threshold < 0) Arrays.fill(counts, cells);
        else scan(canonicalMatrix, threshold, (g,c) -> counts[g]++);
        Integer[] order = new Integer[genes];
        double[] variance = new double[genes];
        for (int g=0; g<genes; g++) {
            order[g]=g;
            double p=(double)counts[g]/cells;
            variance[g]=p*(1-p);
        }
        Arrays.sort(order, Comparator.comparingDouble((Integer g) -> variance[g]).reversed());
        int[] selected=new int[top], rank=new int[genes];
        Arrays.fill(rank,-1);
        for (int i=0;i<top;i++) {
            selected[i]=order[i];
            rank[order[i]]=i;
        }
        double[] scores=new double[cells];
        if (threshold < 0) return new Result(scores,selected,counts);
        int words=(int)(((long)cells+63)/64);
        long[][] bits=new long[top][words];
        scan(canonicalMatrix, threshold, (g,c) -> {
            int i=rank[g];
            if (i>=0) bits[i][c/64] |= 1L << (c%64);
        });
        for (int i=0;i<top;i++) {
            int a=counts[selected[i]];
            if (a==0) continue;
            for (int j=i+1;j<top;j++) {
                int b=counts[selected[j]], both=0;
                for (int w=0;w<words;w++) both+=Long.bitCount(bits[i][w] & bits[j][w]);
                if (both==0) continue;
                long discordant=(long)a+b-2L*both;
                double pa=(double)a/cells, pb=(double)b/cells;
                double probability=pa*(1-pb)+pb*(1-pa);
                // Each off-diagonal pair contributes once for each ordering in B' S B.
                double weight=-2*Binomial.cumulative(discordant-1.0,cells,probability,false,true);
                if (!Double.isFinite(weight)) throw new IOException("Nonfinite binomial pair weight");
                for (int w=0;w<words;w++) {
                    long shared=bits[i][w] & bits[j][w];
                    while (shared!=0) {
                        scores[64*w+Long.numberOfTrailingZeros(shared)]+=weight;
                        shared &= shared-1;
                    }
                }
            }
        }
        return new Result(scores,selected,counts);
    }

    private interface Entry { void accept(int gene,int cell); }

    // Input is the project canonicalizer's integer Matrix Market output, in gene-by-cell order.
    private static void scan(Path matrix,double threshold,Entry entry) throws IOException {
        try (var in=Files.newBufferedReader(matrix)) {
            String line=in.readLine();
            while (line!=null && line.startsWith("%")) line=in.readLine();
            if (line==null) throw new IOException("Missing canonical matrix dimensions");
            while ((line=in.readLine())!=null) {
                var fields=new StringTokenizer(line);
                int gene=Integer.parseInt(fields.nextToken())-1;
                int cell=Integer.parseInt(fields.nextToken())-1;
                if (Double.parseDouble(fields.nextToken())>threshold) entry.accept(gene,cell);
            }
        }
    }

    private ScdsCxds() {}
}
