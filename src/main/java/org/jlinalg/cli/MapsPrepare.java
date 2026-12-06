/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Native HuMingLab MAPS.py contact preparation (revision 0dfac91, original pandas join order). */
final class MapsPrepare {
    private static final String HEADER="\tbin1_mid\tbin2_mid\tcount\t1D_peak_bin1\t1D_peak_bin2"
            +"\teffective_length1\tgc1\tmappability1\tshort_count1\teffective_length2\tgc2\tmappability2\tshort_count2"
            +"\tdist\tlogl\tloggc\tlogm\tlogdist\tlogShortCount";
    private MapsPrepare() {}
    private record Feature(double length,double gc,double map) {}
    private record BedPeaks(BitSet bins,int firstExcluded) {}
    private record Candidate(int x,int y,long count,boolean firstPeak,boolean secondPeak) {}

    private static double value(String s) {
        return switch(s) {
            case "NA","NaN","nan","" -> Double.NaN;
            case "Inf","inf" -> Double.POSITIVE_INFINITY;
            case "-Inf","-inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(s);
        };
    }

    /** Bounds are checked before the arithmetic so starts, ends and read midpoints have no integer overflow. */
    private static long position(String s) throws IOException {
        long v=Long.parseLong(s);
        if(v<0 || v>Integer.MAX_VALUE) throw new IOException("A MAPS BED coordinate must lie between 0 and "+Integer.MAX_VALUE+": "+s);
        return v;
    }

    private static int bin(String start,String end,int size) throws IOException {
        return (int)((position(start)+position(end))/(2L*size));
    }

    @FunctionalInterface private interface Fields { void read(String[] row) throws IOException; }
    private static long scan(Path f,int columns,boolean comments,Fields action) throws IOException {
        long n=0,line=0;
        try(BufferedReader in=FollowupSupport.textReader(f)) {
            String s;
            while((s=in.readLine())!=null) {
                line++;
                if(comments) { int hash=s.indexOf('#'); if(hash>=0) s=s.substring(0,hash); }
                if(s.isBlank()) continue;
                String[] v=s.split("\t",-1);
                if(v.length<columns) throw new IOException("Expected at least "+columns+" tab-separated fields in "+f+" at line "+line);
                try { action.read(v); } catch(NumberFormatException e) { throw new IOException("Invalid MAPS number in "+f+" at line "+line,e); }
                n++;
            }
        }
        if(n==0) throw new IOException("Empty MAPS source table: "+f+". Supply the original nonempty chromosome inputs.");
        return n;
    }

    private static Map<String,BitSet> anchors(MapsInputs.Preparation plan) throws IOException {
        Map<String,BedPeaks> peaks=new HashMap<>();
        Set<String> selected=Set.copyOf(plan.chromosomes());
        scan(plan.peaks(),3,true,row->{
            if(!selected.contains(row[0])) return;
            int first=(int)(position(row[1])/plan.binSize()), end=(int)((position(row[2])+plan.binSize()-1)/plan.binSize());
            if(end<first) throw new IOException("MAPS peak ends before it starts on "+row[0]);
            // MAPS.py 110–117 removes the first preceding bin even if a later overlapping peak covers it.
            BedPeaks acc=peaks.computeIfAbsent(row[0],chr->new BedPeaks(new BitSet(),end-first==4?first-1:-1));
            acc.bins.set(first,end);
        });
        Map<String,BitSet> bins=new HashMap<>();
        for(String chr:selected) {
            BedPeaks p=peaks.get(chr);
            if(p==null) throw new IOException("MAPS.py requires at least one peak for requested chromosome "+chr);
            if(p.firstExcluded>=0) p.bins.clear(p.firstExcluded);
            bins.put(chr,p.bins);
        }
        return bins;
    }

    private static Map<String,Map<Integer,List<Feature>>> features(MapsInputs.Preparation plan) throws IOException {
        Map<String,Map<Integer,List<Feature>>> data=new HashMap<>();
        for(String chr:plan.chromosomes()) data.put(chr,new HashMap<>());
        scan(plan.features(),6,false,row->{
            if(row.length!=6) throw new IOException("MAPS genomic features require exactly 6 columns");
            var chromosome=data.get(row[0]);
            if(chromosome==null) return;
            int b=(int)(position(row[1])/plan.binSize());
            chromosome.computeIfAbsent(b,k->new ArrayList<>(1)).add(new Feature(value(row[3]),value(row[4]),value(row[5])));
        });
        return data;
    }

    /** A primitive, mixed-hash table avoids boxing the millions of possible intra-chromosomal bin pairs. */
    private static final class Counts {
        private long[] keys=new long[256], counts=new long[256];
        private int used;
        private int slot(long k) {
            long h=k;
            h^=h>>>33; h*=0xff51afd7ed558ccdL;h^=h>>>33;
            int mask=keys.length-1,i=(int)h&mask;
            while(keys[i]!=0 && keys[i]!=k) i=(i+1)&mask;
            return i;
        }
        void add(long k) {
            if(used>=keys.length-keys.length/4) {
                long[] oldKeys=keys,oldValues=counts;
                keys=new long[Math.multiplyExact(keys.length,2)];counts=new long[keys.length];
                for(int i=0;i<oldKeys.length;i++) if(oldKeys[i]!=0) {
                    int s=slot(oldKeys[i]); keys[s]=oldKeys[i]; counts[s]=oldValues[i];
                }
            }
            int s=slot(k);
            if(keys[s]==0) { keys[s]=k; used++; }
            counts[s]++;
        }
        long[] sortedKeys() {
            long[] sorted=new long[used]; int n=0;
            for(long k:keys) if(k!=0) sorted[n++]=k;
            Arrays.sort(sorted); return sorted;
        }
        long count(long k) { return counts[slot(k)]; }
    }

    private record Groups(LinkedHashMap<Integer,List<Candidate>> and,LinkedHashMap<Integer,List<Candidate>> xor) {}
    private static Groups groupBySecondBin(Counts counts,BitSet peaks,Map<Integer,List<Feature>> features) {
        var and=new LinkedHashMap<Integer,List<Candidate>>(); var xor=new LinkedHashMap<Integer,List<Candidate>>();
        long[] keys=counts.sortedKeys();
        // Original XOR concatenates bin1 anchored then bin2 anchored before the two stable, grouped metadata joins.
        for(int pass=0;pass<2;pass++) for(long key:keys) {
            int x=(int)(key>>>32), y=(int)key;
            if(peaks.get(x)!=(pass==0) || !features.containsKey(x) || !features.containsKey(y)) continue;
            boolean first=peaks.get(x),second=peaks.get(y);
            var table=first && second?and:xor;
            table.computeIfAbsent(y,k->new ArrayList<>()).add(new Candidate(x,y,counts.count(key),first,second));
        }
        return new Groups(and,xor);
    }

    private static String num(double x) {
        if(Double.isNaN(x)) return "";
        if(x==Double.POSITIVE_INFINITY) return "inf";
        if(x==Double.NEGATIVE_INFINITY) return "-inf";
        return Double.toString(x);
    }
    private static long writeGroup(Path f,MapsInputs.Preparation p, Map<Integer,List<Candidate>> ordered,
            Map<Integer,List<Feature>> metadata, Map<Integer,Long> shorts) throws IOException {
        long max1=0,max2=0,rows=0,id=0;
        for(var group:ordered.values()) for(var c:group) {
            if(metadata.get(c.x).stream().noneMatch(v->v.length>0) || metadata.get(c.y).stream().noneMatch(v->v.length>0)) continue;
            max1=Math.max(max1,shorts.getOrDefault(c.x,0L));max2=Math.max(max2,shorts.getOrDefault(c.y,0L));
        }
        double normalizer=(max1+1.)*(max2+1.), range=(double)p.range()/p.binSize();
        try(BufferedWriter out=Files.newBufferedWriter(f)) {
            out.write(HEADER);out.newLine();
            for(var group:ordered.values()) for(var c:group) {
                long short1=shorts.getOrDefault(c.x,0L),short2=shorts.getOrDefault(c.y,0L);
                int d=c.y-c.x;
                for(Feature l:metadata.get(c.x)) for(Feature r:metadata.get(c.y)) {
                    long index=id++;
                    if(!(l.length>0 && r.length>0)) continue;
                    out.write(String.join("\t",Long.toString(index),num((double)c.x*p.binSize()),num((double)c.y*p.binSize()),
                            Long.toString(c.count),c.firstPeak?"1":"0",c.secondPeak?"1":"0",num(l.length),num(l.gc),num(l.map),
                            num(short1),num(r.length),num(r.gc),num(r.map),num(short2),num(d),
                            num(Math.log((l.length+1)*(r.length+1)/((double)p.binSize()*p.binSize()))),
                            num(Math.log(l.gc*r.gc)),num(Math.log(l.map*r.map)),num(Math.log((1.+d)/range)),
                            num(Math.log((short1+1.)*(short2+1.)/normalizer))));out.newLine();rows++;
                }
            }
        }
        return rows;
    }

    static Map<String,Object> write(MapsInputs.Preparation plan,Path out) throws IOException {
        var peaks=anchors(plan); var allMetadata=features(plan);
        Map<String,Object> stats=new LinkedHashMap<>();
        List<String> warnings=new ArrayList<>();
        try(BufferedWriter qc=Files.newBufferedWriter(out.resolve(plan.qcName()))) {
            for(String chr:plan.chromosomes()) {
                Map<Integer,Long> shorts=new HashMap<>();
                scan(plan.shortFile(chr),3,false,row->{
                    if(row[0].equals(chr)) shorts.merge(bin(row[1],row[2],plan.binSize()),1L,Long::sum);
                });
                Counts pairs=new Counts();
                long[] qcCounts=new long[3]; // all cis, AND, XOR
                BitSet anchored=peaks.get(chr);
                scan(plan.longFile(chr),6,false,row->{
                    if(!chr.equals(row[0]) || !chr.equals(row[3])) return;
                    qcCounts[0]++;
                    int a=bin(row[1],row[2],plan.binSize()),b=bin(row[4],row[5],plan.binSize());
                    int x=Math.min(a,b),y=Math.max(a,b);
                    if(x==y || (long)(y-x)*plan.binSize()>plan.range()) return;
                    boolean hitX=anchored.get(x),hitY=anchored.get(y);
                    if(!hitX && !hitY) return;
                    qcCounts[hitX && hitY ? 1:2]++;
                    pairs.add(((long)x<<32)|(y&0xffffffffL));
                });
                if(qcCounts[0]==0) {
                    warnings.add("No intra-chromosomal contacts for "+chr+". The original program omits its regression tables and QC rows.");
                    continue;
                }
                for(int i=0;i<3;i++) {
                    String set=List.of("AND","XOR","NOT").get(i); long n=i<2?qcCounts[i+1]:qcCounts[0]-qcCounts[1]-qcCounts[2];
                    qc.write(set+"_set\t"+n+"\tnumber of pairs in "+set+" set at chromsome "+chr);qc.newLine();
                }
                var metadata=allMetadata.remove(chr);
                var groups=groupBySecondBin(pairs,anchored,metadata);
                long and=writeGroup(out.resolve(plan.regName(chr,"and")),plan,groups.and,metadata,shorts);
                long xor=writeGroup(out.resolve(plan.regName(chr,"xor")),plan,groups.xor,metadata,shorts);
                stats.put(chr,Map.of("cis_pairs",qcCounts[0],"AND_pairs",qcCounts[1],"XOR_pairs",qcCounts[2],
                        "AND_model_rows",and,"XOR_model_rows",xor));
            }
        }
        return Map.of("chromosomes",stats,"warnings",warnings);
    }
}
