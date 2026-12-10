/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** MACS3 3.0.3 HMMRATAC accessible-region refinement and narrowPeak serialization. */
final class Macs3HmmratacPeaks {
    private Macs3HmmratacPeaks() {}
    record Segment(String chrom, int start, int end, String state) {}
    private record Peak(int start,int end,int summit,float score) {}

    static int write(List<Segment> states, Path foldChangeBedGraph, int minLength, Path output) throws IOException {
        if (minLength<0) throw new IOException("Minimum accessible-region span must be nonnegative");
        Map<String,List<Segment>> candidates=candidates(states,minLength);
        Map<String,List<Peak>> byChrom=new TreeMap<>((a,b)->Arrays.compareUnsigned(a.getBytes(StandardCharsets.UTF_8),b.getBytes(StandardCharsets.UTF_8)));
        Set<String> visited=new HashSet<>();
        String chrom=null;
        int lastEnd=0, runStart=0;
        float value=0;
        Refiner refiner=null;
        try (BufferedReader reader=FollowupSupport.textReader(foldChangeBedGraph)) {
            String line; long row=0;
            while ((line=reader.readLine())!=null) {
                row++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f=line.strip().split("\\s+");
                if (f.length!=4) throw new IOException("Expected four bedGraph columns at row "+row);
                int start, end;
                float next;
                try {
                    start=Integer.parseInt(f[1]); end=Integer.parseInt(f[2]); next=Float.parseFloat(f[3]);
                } catch (NumberFormatException e) { throw new IOException("Invalid fold-change coordinate or value at row "+row,e); }
                if (start<0 || end<=start || !Float.isFinite(next)) throw new IOException("Invalid fold-change interval or nonfinite value at row "+row);
                if (!f[0].equals(chrom)) {
                    if (refiner!=null) refiner.finish(runStart,lastEnd,value);
                    chrom=f[0];
                    if (!visited.add(chrom)) throw new IOException("Group bedGraph rows by chromosome: "+chrom+" reappears at row "+row);
                    List<Segment> calls=candidates.get(chrom);
                    refiner=calls==null?null:new Refiner(calls,byChrom.computeIfAbsent(chrom,k->new ArrayList<>()));
                    // A leading zero block exists even when the first supplied signal is also zero.
                    if (refiner!=null && start>0) refiner.consume(0,start,0);
                    runStart=start;
                } else {
                    if (start<lastEnd) throw new IOException("Overlapping or unsorted bedGraph rows at row "+row);
                    // The source reader uses endpoints. An internal gap thus extends the next
                    // value back to the preceding endpoint. Equal adjacent float32 values coalesce.
                    if (value!=next) {
                        if (refiner!=null) refiner.consume(runStart,lastEnd,value);
                        runStart=lastEnd;
                    }
                }
                value=next; lastEnd=end;
            }
        }
        if (refiner!=null) refiner.finish(runStart,lastEnd,value);
        int count=0;
        try (BufferedWriter writer=Files.newBufferedWriter(output,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)) {
            for (var entry:byChrom.entrySet()) for (Peak peak:entry.getValue()) {
                count++;
                String score=new BigDecimal(10.0*peak.score).toBigInteger().toString();
                writer.write(entry.getKey()+"\t"+peak.start+"\t"+peak.end+"\tMACS_peak_"+count+"\t"+score+
                        "\t.\t0\t0\t0\t"+(peak.summit==-1?-1:peak.summit-peak.start)+"\n");
            }
        }
        return count;
    }

    private static Map<String,List<Segment>> candidates(List<Segment> states, int minLength) throws IOException {
        Map<String,List<Segment>> byChrom=new HashMap<>();
        Set<String> visited=new HashSet<>();
        Segment prior=null, lastOpen=null;
        for (int i=0;i<states.size();i++) {
            Segment s=states.get(i);
            if (s==null || s.chrom==null || s.chrom.isBlank() || s.start<0 || s.end<=s.start ||
                    s.state==null || !Set.of("nuc","open","bg").contains(s.state))
                throw new IOException("Invalid genomic state segment "+(i+1));
            if (prior==null || !prior.chrom.equals(s.chrom)) {
                if (!visited.add(s.chrom)) throw new IOException("Group decoded state segments by chromosome");
            } else if (s.start<prior.end) throw new IOException("Overlapping or unsorted state segments on "+s.chrom);
            prior=s;
            if (i<2) continue;
            Segment first=states.get(i-2), mid=states.get(i-1);
            if (first.chrom.equals(s.chrom) && first.state.equals("nuc") && mid.state.equals("open") && s.state.equals("nuc")
                    && first.end==mid.start && mid.end==s.start && s.end-first.start>minLength) {
                // The original refines accessible_regions[:-1] after removing nucleosomal flanks.
                if (lastOpen!=null) byChrom.computeIfAbsent(lastOpen.chrom,k->new ArrayList<>()).add(lastOpen);
                lastOpen=mid;
            }
        }
        return byChrom;
    }

    /** A shared advancing cursor on the FC blocks and the sorted open candidate intervals. */
    private static final class Refiner {
        private final List<Segment> calls;
        private final List<Peak> result;
        private final List<Integer> centers=new ArrayList<>();
        private int next, first, last;
        private float max;
        Refiner(List<Segment> calls,List<Peak> result) {this.calls=calls;this.result=result;}
        void consume(int left,int right,float val) throws IOException {
            while (next<calls.size()) {
                Segment target=calls.get(next);
                if (right<=target.start) return;
                if (left>=target.end) {
                    if (centers.isEmpty()) throw new IOException("MACS3 peak refinement encountered an empty overlap for "+target.chrom+":"+target.start+"-"+target.end+
                            ". Inspect the full fold-change track and adjacent candidate peaks on shared plateaus");
                    close(); next++; continue;
                }
                int a=Math.max(left,target.start), b=Math.min(right,target.end);
                if (centers.isEmpty()) first=a;
                last=b;
                // Source stores signed 32-bit boundaries and chooses the lower median plateau center.
                int center=(a+b)/2;
                if (max==0 || val>max) {max=val;centers.clear();centers.add(center);}
                else if (val==max) centers.add(center);
                return; // Even a score block extending beyond the current peak is consumed.
            }
        }
        private void close() {
            result.add(new Peak(first,last,centers.get((centers.size()-1)/2),max));
            centers.clear();max=0;
        }
        void finish(int left,int right,float val) throws IOException {
            consume(left,right,val);
            if (!centers.isEmpty()) close();
        }
    }
}
