/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.StringTokenizer;

/** Double-precision selected assay, grouped by cell, with implicit centering. */
final class ScaterAssay {
    final List<String> cells, features;
    final int[] start, index;
    final double[] values, offset;
    final double totalVariance;
    final int droppedForScale;

    private ScaterAssay(List<String> cells, List<String> features, int[] start, int[] index, double[] values,
                        double[] offset, double totalVariance, int droppedForScale) {
        this.cells=cells; this.features=features; this.start=start; this.index=index;
        this.values=values; this.offset=offset; this.totalVariance=totalVariance; this.droppedForScale=droppedForScale;
    }

    static List<String> names(Path file, boolean unique) throws IOException {
        var names = new ArrayList<String>();
        var seen = unique ? new HashSet<String>() : null;
        try (var in = FollowupSupport.textReader(file)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank() || line.indexOf('\t')>=0 || (unique && !seen.add(line)))
                    throw new IOException("Expected one nonblank " + (unique ? "unique " : "") + "identifier per line in "+file);
                names.add(line);
            }
        }
        if (names.isEmpty()) throw new IOException("Empty identifier roster "+file);
        return names;
    }

    @FunctionalInterface
    private interface Entry { void add(int gene,int cell,double value) throws IOException; }

    private static void scan(Path file, int genes, int cells, Entry entry) throws IOException {
        try (var in=FollowupSupport.textReader(file)) {
            String header=in.readLine();
            if (header==null || !header.strip().matches("(?i)%%MatrixMarket\\s+matrix\\s+coordinate\\s+(integer|real)\\s+general"))
                throw new IOException("Supply a real or integer general coordinate MatrixMarket assay, genes by cells");
            String line;
            do { line=in.readLine(); } while (line!=null && (line.isBlank() || line.stripLeading().startsWith("%")));
            if (line==null) throw new IOException("Missing MatrixMarket dimensions");
            var size=new StringTokenizer(line);
            if (size.countTokens()!=3 || Integer.parseInt(size.nextToken())!=genes || Integer.parseInt(size.nextToken())!=cells)
                throw new IOException("Matrix dimensions differ from the gene and cell rosters. Supply genes by cells");
            long declared=Long.parseLong(size.nextToken()), actual=0;
            if (declared<0) throw new IOException("Negative MatrixMarket entry count");
            while ((line=in.readLine())!=null) {
                if (line.isBlank() || line.stripLeading().startsWith("%")) continue;
                var fields=new StringTokenizer(line);
                if (fields.countTokens()!=3) throw new IOException("Malformed MatrixMarket entry "+(actual+1));
                int g=Integer.parseInt(fields.nextToken())-1, c=Integer.parseInt(fields.nextToken())-1;
                double value=Double.parseDouble(fields.nextToken());
                if (g<0 || g>=genes || c<0 || c>=cells || !Double.isFinite(value) || ++actual>declared)
                    throw new IOException("Invalid coordinate, value or count at MatrixMarket entry "+actual);
                entry.add(g,c,value);
            }
            if (actual!=declared) throw new IOException("MatrixMarket record count differs from the declared count");
        }
    }

    private static int[] starts(int[] counts) throws IOException {
        int[] start=new int[counts.length+1];
        long sum=0;
        for (int i=0;i<counts.length;i++) {
            sum+=counts[i];
            if (sum>Integer.MAX_VALUE-8L) throw new IOException("Selected sparse assay exceeds Java array capacity. Export the selected genes");
            start[i+1]=(int)sum;
        }
        return start;
    }

    static ScaterAssay read(Path matrix, List<String> genes, List<String> cells, List<String> subset,
                            int ntop, boolean scale) throws IOException {
        int p=genes.size(), n=cells.size();
        if (n<2) throw new IOException("At least two cells are required for sample variances");
        boolean[] load=new boolean[p];
        int[] requested=null;
        if (subset!=null) {
            var ids=new HashMap<String,Integer>();
            for (int i=0;i<p;i++) ids.put(genes.get(i),i);
            requested=new int[subset.size()];
            for (int i=0;i<requested.length;i++) {
                Integer g=ids.get(subset.get(i));
                if (g==null) throw new IOException("Feature absent from assay: "+subset.get(i));
                requested[i]=g; load[g]=true;
            }
        } else Arrays.fill(load,true);

        int[] counts=new int[n];
        scan(matrix,p,n,(g,c,x)->{if (load[g] && x!=0) counts[c]=Math.incrementExact(counts[c]);});
        int[] original=starts(counts), cursor=original.clone();
        long capacity=original[n];
        if (capacity*24L>Runtime.getRuntime().maxMemory()*0.8)
            throw new IOException("Selected coordinates exceed the heap budget. Increase Java -Xmx or export only the selected genes");
        int[] indices=new int[(int)capacity]; double[] data=new double[(int)capacity];
        scan(matrix,p,n,(g,c,x)->{
            if (!load[g] || x==0) return;
            if (cursor[c]>=original[c+1]) throw new IOException("Assay changed between input passes");
            int loc=cursor[c]++; indices[loc]=g; data[loc]=x;
        });
        for (int c=0;c<n;c++) if (cursor[c]!=original[c+1]) throw new IOException("Assay changed between input passes");

        // Merge repeated coordinates in source order, then include implicit zeros in each sample variance.
        int[] uniqueStart=new int[n+1], touched=new int[p], tag=new int[p], observed=new int[p];
        double[] sums=new double[p], mean=new double[p], variance=new double[p];
        int compact=0;
        for (int c=0;c<n;c++) {
            int used=0;
            for (int i=original[c];i<original[c+1];i++) {
                int g=indices[i];
                if (tag[g]!=c+1) { tag[g]=c+1; touched[used++]=g; sums[g]=data[i]; }
                else sums[g]+=data[i];
            }
            for (int t=0;t<used;t++) {
                int g=touched[t]; double x=sums[g];
                if (x==0) continue;
                if (!Double.isFinite(x)) throw new IOException("Duplicate entries overflowed for "+genes.get(g));
                indices[compact]=g; data[compact++]=x;
                double delta=x-mean[g];
                mean[g]+=delta/++observed[g];
                variance[g]+=delta*(x-mean[g]);
            }
            uniqueStart[c+1]=compact;
        }
        for (int g=0;g<p;g++) {
            double fraction=observed[g]/(double)n;
            double zeroCorrection=observed[g]==n ? 0 : mean[g]*mean[g]*fraction*(n-observed[g]);
            variance[g]=(variance[g]+zeroCorrection)/(n-1);
            mean[g]*=fraction;
            if (!Double.isFinite(variance[g])) throw new IOException("Feature variance exceeds double precision: "+genes.get(g));
        }
        if (requested==null) {
            Integer[] order=new Integer[p];
            for (int g=0;g<p;g++) order[g]=g;
            Arrays.sort(order,Comparator.comparingDouble((Integer g)->variance[g]).reversed());
            requested=Arrays.stream(order).limit(ntop).mapToInt(Integer::intValue).toArray();
        }
        int[] selected=Arrays.stream(requested).filter(g->!scale || variance[g]>=1e-8).toArray();
        if (selected.length==0) throw new IOException("No retained genes after the scater sample-variance threshold for scaling");
        int[] first=new int[p], next=new int[selected.length], copies=new int[p];
        Arrays.fill(first,-1);
        var labels=new ArrayList<String>();
        double[] offset=new double[selected.length], divisor=new double[selected.length], base=new double[selected.length];
        double total=0;
        for (int j=0;j<selected.length;j++) {
            int g=selected[j];
            labels.add(genes.get(g)); next[j]=first[g]; first[g]=j; copies[g]++;
            divisor[j]=scale ? Math.sqrt(variance[g]) : 1;
            // Subtract a per-feature reference before multiplying a dense, nearly constant gene.
            base[j]=observed[g]==n ? mean[g] : 0;
            offset[j]=(mean[g]-base[j])/divisor[j];
            total+=scale ? 1 : variance[g];
        }
        if (!Double.isFinite(total)) throw new IOException("Total selected-feature variance exceeds double precision");
        Arrays.fill(counts,0);
        for (int c=0;c<n;c++) {
            for (int i=uniqueStart[c];i<uniqueStart[c+1];i++)
                counts[c]=Math.addExact(counts[c],copies[indices[i]]);
        }
        int[] outStart=starts(counts);
        if (outStart[n]*12L+capacity*12L>Runtime.getRuntime().maxMemory()*0.8)
            throw new IOException("Selected feature repeats exceed the heap budget. Increase Java -Xmx or reduce the assay");
        double[] outX=new double[outStart[n]]; int[] outG=new int[outStart[n]];
        for (int c=0;c<n;c++) {
            int dest=outStart[c];
            for (int i=uniqueStart[c];i<uniqueStart[c+1];i++) {
                for (int j=first[indices[i]];j!=-1;j=next[j]) {
                    outG[dest]=j; outX[dest++]=(data[i]-base[j])/divisor[j];
                }
            }
        }
        return new ScaterAssay(cells,labels,outStart,outG,outX,offset,total,requested.length-selected.length);
    }

    /** Centered sample covariance times v; costs two visits to each stored expression value. */
    double[] covarianceTimes(double[] v) {
        int p=features.size(), n=cells.size();
        double constant=0;
        for (int j=0;j<p;j++) constant+=offset[j]*v[j];
        double[] result=new double[p]; double columnSum=0;
        for (int c=0;c<n;c++) {
            double score=-constant;
            for (int i=start[c];i<start[c+1];i++) score+=values[i]*v[index[i]];
            columnSum+=score;
            for (int i=start[c];i<start[c+1];i++) result[index[i]]+=values[i]*score;
        }
        for (int j=0;j<p;j++) result[j]=(result[j]-offset[j]*columnSum)/(n-1);
        return result;
    }
}
