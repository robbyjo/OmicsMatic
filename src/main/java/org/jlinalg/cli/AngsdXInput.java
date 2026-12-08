/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.TreeMap;
import java.util.zip.GZIPInputStream;

/** Site ascertainment and one-base sampling as in ANGSD misc/contamination. */
final class AngsdXInput {
    record Marker(int position, int first, int second, double frequency) {}
    record Site(int position, int major, int depth, int errors, int flankDepth, int flankErrors,
                int sampledError, int sampledFlankErrors, double nonMajorFrequency) {}
    record Data(List<Site> sites, int panelSize, long countRows, long depthPassing) {}
    record Filters(int start, int end, double minMaf, int minDepth, int maxDepth, boolean skipTransitions) {
        Filters {
            if (start<0 || end<start || !Double.isFinite(minMaf) || minMaf<0 || minMaf>0.5
                    || minDepth<1 || maxDepth<minDepth) throw new IllegalArgumentException("Invalid coordinate, frequency or depth range");
        }
    }

    private AngsdXInput() {}

    static List<Marker> panel(Path file, Filters config) throws IOException {
        var byPosition=new TreeMap<Integer,Marker>();
        try (var r=FollowupSupport.textReader(file)) {
            if (r.readLine()==null) throw new IOException("Empty ANGSD HapMap panel");
            String line;
            for (int index=2;(line=r.readLine())!=null;index++) {
                if (line.isBlank()) continue;
                String[] x=line.strip().split("\\s+");
                if (x.length<5) throw new IOException("Expected position, allele, frequency, strand and second allele at HapMap line "+index);
                int pos=Integer.parseInt(x[0]);
                if (pos<config.start || pos>config.end) continue;
                int a=base(x[1]), b=base(x[4]);
                if (a<0 || b<0 || a==b) continue;
                double f=Double.parseDouble(x[2]);
                if (!Double.isFinite(f) || f<0 || f>1) throw new IOException("Invalid frequency at HapMap line "+index);
                if (Math.min(f,1-f)<config.minMaf) continue;
                if (x[3].equals("-")) {a=3-a;b=3-b;}
                if (config.skipTransitions && Math.abs(a-b)==2) continue;
                byPosition.putIfAbsent(pos,new Marker(pos,a,b,f));
            }
        }
        if (byPosition.isEmpty()) throw new IOException("No eligible HapMap sites. Check contig, frequency, build and coordinate range");
        var sites=new ArrayList<Marker>();
        Marker previous=null;
        for (var next:byPosition.values()) {
            if (previous!=null && (long)next.position-previous.position>=10) sites.add(previous);
            previous=next;
        }
        sites.add(previous);
        return sites;
    }

    private static int base(String label) {
        return label.isEmpty() ? -1 : "ACGT".indexOf(Character.toUpperCase(label.charAt(0)));
    }

    /** POSIX srand48/drand48, including the draw made at invariant positions. */
    static final class Sampler {
        private long state;
        Sampler(long seed) {state=((seed & 0xffffffffL)<<16)|0x330eL;}
        double uniform() {
            state=(0x5deece66dL*state+11)&0xffffffffffffL;
            return state*0x1.0p-48;
        }
    }

    static Data read(Path counts, List<Marker> panel, Filters config, long seed, VariantScoreAnalysis.TableWriter trace)
            throws IOException {
        var sites=new ArrayList<Site>();
        var random=new Sampler(seed);
        int cursor=0, filled=0, previous=0;
        int[][] window=new int[9][4];
        int[] countsAtPosition=new int[4];
        long records=0,passing=0;
        try (var raw=new BufferedInputStream(Files.newInputStream(counts))) {
            raw.mark(2);
            boolean gzip=raw.read()==31 && raw.read()==139;
            raw.reset();
            try (var in=new DataInputStream(new BufferedInputStream(gzip ? new GZIPInputStream(raw) : raw,65536))) {
                for (int low;(low=in.read())!=-1;) {
                    int position=low | in.readUnsignedByte()<<8 | in.readUnsignedByte()<<16 | in.readUnsignedByte()<<24;
                    if (position<=previous) throw new IOException("ANGSD counts require a single chromosome with strictly increasing positive positions");
                    previous=position;
                    int pos=position-1;
                    int depth=0;
                    for (int j=0;j<4;j++) {
                        int c=Integer.reverseBytes(in.readInt());
                        if (c<0) throw new IOException("Negative base count at "+position);
                        countsAtPosition[j]=c;
                        depth=Math.addExact(depth,c);
                    }
                    records++;
                    if (depth<config.minDepth || depth>config.maxDepth) continue;
                    passing++;
                    while (cursor<panel.size() && (long)pos>panel.get(cursor).position+4L) {
                        cursor++;
                        filled=0;
                    }
                    if (cursor>=panel.size()) continue;
                    Marker marker=panel.get(cursor);
                    long offset=(long)pos-marker.position+4;
                    if (offset<0) continue;
                    System.arraycopy(countsAtPosition,0,window[(int)offset],0,4);
                    filled++;
                    if (offset==8 && filled==9) {
                        sites.add(summarize(marker,window,random,trace));
                    }
                }
            } catch (EOFException e) {
                throw new IOException("Incomplete 20-byte ANGSD counts record after "+records+" positions",e);
            }
        }
        return new Data(sites,panel.size(),records,passing);
    }

    private static Site summarize(Marker marker,int[][] window,Sampler random,VariantScoreAnalysis.TableWriter trace)
            throws IOException {
        int major=0, depth=0, errors=0, sample=0, flankDepth=0, flankErrors=0, flankSample=0;
        for (int j=0;j<9;j++) {
            int[] c=window[j];
            int highest=0;
            for (int k=1;k<4;k++) if (c[k]>c[highest]) highest=k;
            int n=Arrays.stream(c).sum(), e=n-c[highest];
            int sampled=random.uniform()<1.0-e/(double)n ? 0 : 1;
            if (j==4) {
                major=highest; depth=n; errors=e; sample=sampled;
            } else {
                flankDepth=Math.addExact(flankDepth,n);
                flankErrors=Math.addExact(flankErrors,e);
                flankSample+=sampled;
            }
            if (trace!=null) trace.printRecord(marker.position+j-4,j-4,c[0],c[1],c[2],c[3]);
        }
        double f=major==marker.first ? 1-marker.frequency : marker.frequency;
        return new Site(marker.position,major,depth,errors,flankDepth,flankErrors,sample,flankSample,f);
    }
}
