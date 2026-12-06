/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Inclusive SEG intervals projected onto markers, preserving the supplied units and marker order. */
final class GisticMarkers {
    private GisticMarkers() {}
    private record Segment(long start,long end,double value) {}
    private static final class State {
        int covered,amp,del;
        double ampTotal,delTotal;
        void add(State change) {
            covered+=change.covered; amp+=change.amp; del+=change.del;
            ampTotal+=change.ampTotal; delTotal+=change.delTotal;
            if (amp==0) ampTotal=0;
            if (del==0) delTotal=0;
        }
        void event(int sign,double value,double ta,double td) {
            covered+=sign;
            if(value>ta) {amp+=sign; ampTotal+=sign*value;}
            if(value< -td) {del+=sign; delTotal-=sign*value;}
        }
    }
    private record Index(long[] points,State[] states) {
        State at(long bp) {
            int k=Arrays.binarySearch(points,bp);
            if(k<0) k=-k-2;
            return k<0 ? new State() : states[k];
        }
    }
    private static long position(String raw) throws IOException {
        long bp=Long.parseLong(raw);
        if(bp<1 || bp==Long.MAX_VALUE) throw new IOException("Expected positive base coordinate: "+raw);
        return bp;
    }
    private static boolean header(String[] row,String... labels) {
        if(row.length<3) return false;
        return Arrays.stream(labels).anyMatch(s->s.equalsIgnoreCase(row[2].strip()));
    }
    private static Map<String,Index> index(Path seg,double ta,double td,Set<String> samples) throws IOException {
        Map<String,Map<String,List<Segment>>> chromosomes=new HashMap<>();
        try(var in=new GisticResults.Input(seg)) {
            String[] r; boolean first=true;
            while((r=in.next())!=null) {
                if(first && header(r,"start","Start.bp","loc.start","start_position")) {first=false; continue;}
                first=false;
                if(r.length!=6 || r[0].isBlank() || r[1].isBlank()) throw in.error("Expected six non-shifted SEG fields (sample, chromosome, start, end, probes, value).");
                String chr=GisticTable.chromosome(r[1]);
                long start=position(r[2]),end=position(r[3]);
                double value=FollowupSupport.finite(r[5],"SEG value");
                if(end<start) throw in.error("Reversed segment coordinates.");
                samples.add(r[0]);
                chromosomes.computeIfAbsent(chr,key->new HashMap<>()).computeIfAbsent(r[0],key->new ArrayList<>()).add(new Segment(start,end,value));
            }
        }
        if(samples.isEmpty()) throw new IOException("SEG has no observations.");
        Map<String,Index> result=new HashMap<>();
        for(var chrom:chromosomes.entrySet()) {
            NavigableMap<Long,State> events=new TreeMap<>();
            for(var sample:chrom.getValue().entrySet()) {
                sample.getValue().sort(Comparator.comparingLong(Segment::start));
                long last=0;
                for(Segment s:sample.getValue()) {
                    if(s.start<=last) throw new IOException("Overlapping inclusive segments for "+sample.getKey()+" on chromosome "+chrom.getKey()+" at "+s.start);
                    events.computeIfAbsent(s.start,k->new State()).event(1,s.value,ta,td);
                    events.computeIfAbsent(s.end+1,k->new State()).event(-1,s.value,ta,td);
                    last=s.end;
                }
            }
            long[] points=new long[events.size()]; State[] states=new State[points.length]; State current=new State(); int i=0;
            for(var event:events.entrySet()) {
                current.add(event.getValue()); State snapshot=new State(); snapshot.add(current);
                points[i]=event.getKey(); states[i++]=snapshot;
            }
            result.put(chrom.getKey(),new Index(points,states));
        }
        return result;
    }
    private static String fraction(double n,int d) {return d==0 ? "" : Double.toString(n/d);}
    static long write(Path segments,Path markers,Map<String,String> options,Path out) throws IOException {
        String unit=FollowupSupport.required(options,"unit"),denominator=options.getOrDefault("denominator","covered");
        if(!Set.of("copy-change","log2").contains(unit)) throw new IOException("--unit must specify copy-change (absolute copies minus two) or log2 (log2 copy ratio). Thresholds are in that same unit.");
        if(!Set.of("cohort","covered").contains(denominator)) throw new IOException("--denominator must be covered or cohort.");
        double ta=FollowupSupport.number(options,"amp-threshold",0.1),td=FollowupSupport.number(options,"del-threshold",0.1);
        if(ta<0 || td<0) throw new IOException("Threshold magnitudes must be nonnegative.");
        Set<String> cohort=new HashSet<>();
        Map<String,Index> indices=index(segments,ta,td,cohort);
        long count=0;
        try(var in=new GisticResults.Input(markers); var writer=Files.newBufferedWriter(out.resolve("marker-profile.tsv"))) {
            writer.write("marker\tchromosome\tposition\tn_cohort\tn_covered\tamp_count\tdel_count\tamp_frequency\tdel_frequency\tamp_mean\tdel_mean\n");
            boolean first=true; String[] row;
            while((row=in.next())!=null) {
                if(first && header(row,"position","bp","pos","marker position","Marker Position (bp)")) {first=false; continue;}
                first=false;
                if(row.length!=3 || row[0].isBlank() || row[1].isBlank()) throw in.error("Expected marker ID, chromosome and position.");
                long bp=position(row[2]); Index idx=indices.get(GisticTable.chromosome(row[1]));
                State s=idx==null?new State():idx.at(bp); int d=denominator.equals("cohort")?cohort.size():s.covered;
                FollowupSupport.row(writer,new String[]{row[0],row[1],row[2],Integer.toString(cohort.size()),Integer.toString(s.covered),
                        Integer.toString(s.amp),Integer.toString(s.del),fraction(s.amp,d),fraction(s.del,d),fraction(s.ampTotal,s.amp),fraction(s.delTotal,s.del)});
                count++;
            }
        }
        if(count==0) throw new IOException("Marker file contains no marker locations.");
        return count;
    }
}
