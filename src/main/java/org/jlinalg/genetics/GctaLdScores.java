/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.io.InterruptedIOException;
import java.util.ArrayList;
import java.util.List;

/** Additive hard-call scores for GCTA 1.94.1's overlapping LD blocks.
 * See docs/literature/gcta-ld-score.md for precision and supported limits. */
public final class GctaLdScores {
    private GctaLdScores() { }

    /** Fill every entry with copies of BIM A1 (0, 1, 2), or -1 for a missing call. */
    @FunctionalInterface public interface Calls {
        void read(int marker, byte[] row) throws IOException;
    }
    public record Marker(int chromosome, long bp) { }
    public record Score(double a1Frequency, double mean, int neighbors, double maximum,
                        double score, Double regional) { }
    public record Result(List<Score> rows, long pairs, long missingCalls, int zeroNormMarkers,
                         int regionsAcrossChromosomes, int markersPerRegion, long nearCutoffPairs) { }
    private record Block(int first, int last, int split) {
        int size() { return last-first+1; }
        long pairs() {
            return split<0 ? (long)size()*(size()-1)/2 : (long)(split-first+1)*(last-split);
        }
    }
    private record Layout(List<Block> main, List<Block> shifted) { }

    /** GCTA tests the terminal marker before a chromosome change. In LD mode, short
     * tails fold into the preceding interval. In region mode, the upstream tail
     * test uses the length at the previous split, always above the split limit. */
    private static Layout layout(Marker[] map, int width, int minMarkers, boolean regional) {
        var ends=new ArrayList<Integer>();
        ends.add(0);
        boolean initial=true;
        for (int i=1; i<map.length; i++) {
            int start=ends.get(ends.size()-1);
            boolean terminal=i==map.length-1;
            boolean reset=map[i].chromosome!=map[start].chromosome
                    || (!regional && map[i].bp-map[i-1].bp>1_000_000);
            if (terminal || reset) {
                int end=terminal ? i : i-1;
                if (!regional && !initial && map[end].bp-map[start].bp<=width*0.5) {
                    ends.remove(ends.size()-1);
                    ends.remove(ends.size()-1);
                }
                ends.add(end);
                if (!terminal) ends.add(i);
                initial=true;
            } else if (map[i].bp-map[start].bp>width && i-start>minMarkers) {
                ends.add(i-1);
                ends.add(i);
                initial=false;
            }
        }
        // Endpoints are monotone. De-duplicate only after terminal merges.
        var points=new ArrayList<Integer>();
        for (int p:ends) if (points.isEmpty() || points.get(points.size()-1)!=p) points.add(p);
        var primary=new ArrayList<Block>();
        var shifted=new ArrayList<Block>();
        int left=-1, split=-1;
        for (int i=1; i<points.size(); i++) {
            int a=points.get(i-1), b=points.get(i);
            if (b-a<2) continue;
            boolean same=map[a].chromosome==map[b].chromosome;
            if (same || regional) primary.add(new Block(a,b,-1));
            if (points.size()<=2 || !same) continue;
            int middle=a+(b-a)/2;
            if (left>=0 && middle-left>=2 && (regional || map[left].chromosome==map[middle].chromosome))
                shifted.add(new Block(left,middle,split));
            left=middle+1;
            split=b;
        }
        return new Layout(primary,shifted);
    }

    /** A zero region size selects per-marker scores alone. Work counts one pass
     * over all selected calls plus one sample product per visited marker pair. */
    public static Result calculate(List<Marker> markers, int samples, Calls calls,
            int windowBp, int regionBp, double cutoff, boolean adjusted,
            long maximumCells, long maximumWork) throws IOException {
        int m=markers.size();
        if (m==0 || samples<1 || (adjusted && samples<=2))
            throw new IOException("Require markers and samples, with at least three samples for adjusted LD");
        if (windowBp<1000 || windowBp>20_000_000 || (regionBp!=0 && regionBp<10000)
                || !(cutoff>=0 && cutoff<=1)) throw new IOException("Invalid LD window, region or r-squared cutoff");
        if ((long)m*samples>maximumCells) throw new IOException("maximum_native_cells exceeded before LD fitting");
        Marker[] map=markers.toArray(Marker[]::new);
        for (int i=0; i<m; i++) {
            Marker v=map[i];
            if (v.chromosome<1 || v.bp<0 || v.bp>Integer.MAX_VALUE
                    || (i>0 && (v.chromosome<map[i-1].chromosome
                    || (v.chromosome==map[i-1].chromosome && v.bp<map[i-1].bp))))
                throw new IOException("Require selected BIM markers sorted by chromosome and 32-bit position");
        }
        Layout ld=layout(map,windowBp,0,false);
        long pairs=0;
        for (var blocks:List.of(ld.main,ld.shifted)) for (Block block:blocks) {
            if (block.size()>10000)
                throw new IOException("Blocks above 10,000 markers require the original split-block engine");
            pairs+=block.pairs();
        }
        if (pairs+m>maximumWork/samples) throw new IOException("maximum_work exceeded before LD fitting");
        int meanSize=0;
        Layout regions=null;
        if (regionBp>0) {
            var initial=layout(map,regionBp,0,true).main;
            if (initial.isEmpty()) throw new IOException("Regional LD needs a segment with at least three markers");
            meanSize=(int)(initial.stream().mapToLong(Block::size).sum()/initial.size());
            regions=layout(map,0,meanSize,true);
        }

        var x=new float[m][];
        var inverse=new double[m];
        var freq=new double[m];
        var row=new byte[samples];
        long missing=0;
        int zero=0;
        for (int i=0; i<m; i++) {
            interrupt();
            calls.read(i,row);
            long copies=0;
            int observed=0;
            for (byte g:row) {
                if (g==-1) missing++;
                else if (g>=0 && g<=2) { copies+=g; observed++; }
                else throw new IOException("Invalid additive genotype");
            }
            double mu=observed==0 ? 0 : (double)copies/observed;
            freq[i]=mu*0.5;
            double variance=mu*(1-freq[i]);
            double scale=variance==0 ? 0 : Math.sqrt(1/variance);
            x[i]=new float[samples];
            for (int k=0; k<samples; k++)
                x[i][k]=row[k]<0 ? 0 : (float)((float)(row[k]-mu)*scale);
            float norm=dot(x[i],x[i]);
            if (norm<1e-30) zero++;
            else inverse[i]=1/Math.sqrt(norm);
        }
        var means=new double[m];
        var count=new int[m];
        var max=new double[m];
        long near=0;
        for (var blocks:List.of(ld.main,ld.shifted)) for (Block b:blocks) {
            boolean cross=b.split>=0;
            var sums=new double[b.size()];
            var counts=new int[b.size()];
            var maxima=new double[b.size()];
            for (int i=b.first; i<=(cross ? b.split : b.last-1); i++) {
                interrupt();
                for (int j=(cross ? b.split : i)+1; j<=b.last; j++) {
                    float r=(float)(dot(x[i],x[j])*(inverse[i]*inverse[j]));
                    float r2=r*r;
                    int u=i-b.first, v=j-b.first;
                    maxima[u]=Math.max(maxima[u],r2);
                    maxima[v]=Math.max(maxima[v],r2);
                    if (cutoff>0 && Math.abs(r2-cutoff)<=1e-6) near++;
                    if (r2<cutoff) continue;
                    double value=adjusted ? r2-(1.0-r2)/(samples-2.0) : r2;
                    sums[u]+=value;
                    sums[v]+=value;
                    counts[u]++;
                    counts[v]++;
                }
            }
            for (int i=b.first; i<=b.last; i++) {
                int j=i-b.first;
                if (cross && counts[j]==0) continue;
                double local=counts[j]==0 ? 0 : sums[j]/counts[j];
                max[i]=Math.max(max[i],maxima[j]);
                means[i]=cross ? (means[i]*count[i]+sums[j])/(count[i]+counts[j]) : local;
                count[i]+=counts[j];
            }
        }
        double[] scores=new double[m], smoothed=new double[m];
        for (int i=0; i<m; i++) {
            double score=1.0+means[i]*count[i];
            scores[i]=regions==null ? score : (float)score;
        }
        int crossing=0;
        if (regions!=null) for (var blocks:List.of(regions.main,regions.shifted)) for (Block b:blocks) {
            if (map[b.first].chromosome!=map[b.last].chromosome) crossing++;
            double mean=0;
            for (int j=b.first; j<=b.last; j++) mean+=scores[j];
            mean/=b.size();
            for (int j=b.first; j<=b.last; j++) smoothed[j]=b.split<0 ? mean : (smoothed[j]+mean)*0.5;
        }
        var rows=new ArrayList<Score>(m);
        for (int i=0; i<m; i++) rows.add(new Score(freq[i],regions==null ? means[i] : (float)means[i],
                count[i],max[i],scores[i],regions==null ? null : smoothed[i]));
        return new Result(List.copyOf(rows),pairs,missing,zero,crossing,meanSize,near);
    }

    private static void interrupt() throws InterruptedIOException {
        if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("LD scoring interrupted");
    }

    private static float dot(float[] a, float[] b) {
        // Fixed order and wider summation avoid dependence on vector hardware.
        double total=0;
        for (int i=0; i<a.length; i++) total+=a[i]*b[i];
        return (float)total;
    }
}
