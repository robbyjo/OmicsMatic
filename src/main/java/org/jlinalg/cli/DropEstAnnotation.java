/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.OverlapDetector;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** Per-transcript endpoint queries; positions are one-based inclusive throughout. */
final class DropEstAnnotation {
    static final int EXON=1, INTRON=2, OUTSIDE=4;
    record Match(String gene,int mark) {}
    private static final Match NONE = new Match("",0);
    private static final Pattern ATTRIBUTE=Pattern.compile("(?:^|;)\\s*(gene_id|transcript_id|gene_name)\\s+\"([^\"]+)\"\\s*(?=;|$)");
    private record Segment(int first,int last,int mark) {}
    private record TranscriptKey(String chr,String id) {}
    private static final class Transcript {
        final String gene;
        final List<Segment> intervals=new ArrayList<>();
        Transcript(String gene) { this.gene=gene; }
        void finish() throws IOException {
            intervals.sort(Comparator.comparingInt(Segment::first).thenComparingInt(Segment::last));
            int kept=0;
            for (int i=0;i<intervals.size();i++) {
                Segment cur=intervals.get(i);
                if (kept>0) {
                    Segment prev=intervals.get(kept-1);
                    if (cur.first<=prev.last && cur.mark!=prev.mark)
                        throw new IOException("Overlapping exon and explicit intron in a transcript of " + gene);
                    if (cur.mark==prev.mark && (long)cur.first<=1L+prev.last) {
                        intervals.set(kept-1,new Segment(prev.first,Math.max(cur.last,prev.last),cur.mark)); continue;
                    }
                }
                intervals.set(kept++,cur);
            }
            intervals.subList(kept,intervals.size()).clear();
        }
        int at(int pos,boolean explicitIntrons) {
            int lo=0,hi=intervals.size();
            while (lo<hi) {
                int mid=lo+(hi-lo)/2;
                if (intervals.get(mid).last<pos) lo=mid+1; else hi=mid;
            }
            if (lo<intervals.size() && intervals.get(lo).first<=pos) return intervals.get(lo).mark;
            return explicitIntrons?0:INTRON;
        }
    }

    private final OverlapDetector<Transcript> index=new OverlapDetector<>(0,0);
    final Set<String> chromosomes=new HashSet<>();
    final boolean explicitIntrons;

    DropEstAnnotation(Path path) throws IOException {
        var records=new HashMap<TranscriptKey,Transcript>();
        var geneById=new HashMap<String,String>();
        boolean explicit=false;
        try (var in=FollowupSupport.textReader(path)) {
            String row;
            while ((row=in.readLine())!=null) {
                if (row.isBlank() || row.startsWith("#")) continue;
                String[] f=row.split("\t",9);
                if (f.length!=9) throw new IOException("Expected nine tab-separated GTF columns");
                int type=switch(f[2]) {case "exon"->EXON; case "intron"->INTRON; default->0;};
                if (type==0) continue;
                int start=Integer.parseInt(f[3]),end=Integer.parseInt(f[4]);
                if (start<=0 || end<start) throw new IOException("Invalid GTF coordinates");
                String id="",name="",tx="";
                var m=ATTRIBUTE.matcher(f[8]);
                while (m.find()) switch(m.group(1)) {
                    case "gene_id" -> id=m.group(2); case "gene_name" -> name=m.group(2); case "transcript_id" -> tx=m.group(2);
                    default -> throw new AssertionError(m.group(1));
                }
                if (id.isEmpty()) id=name;
                if (id.isEmpty()) throw new IOException("An exon or intron lacks both gene_name and gene_id");
                if (tx.isEmpty()) tx=id;
                String gene=name.isEmpty()?id:name;
                String previous=geneById.putIfAbsent(tx,gene);
                if (previous!=null && !previous.equals(gene)) throw new IOException("Ambiguous gene for transcript " + tx);
                records.computeIfAbsent(new TranscriptKey(f[0],tx),key->new Transcript(gene)).intervals.add(new Segment(start,end,type));
                if (type==INTRON) explicit=true;
            }
        }
        if (records.isEmpty()) throw new IOException("The GTF contains no usable exon or intron records");
        this.explicitIntrons=explicit;
        for (var entry:records.entrySet()) {
            String chr=entry.getKey().chr;
            Transcript tx=entry.getValue(); tx.finish();
            index.addLhs(tx,new Interval(chr,tx.intervals.get(0).first,tx.intervals.get(tx.intervals.size()-1).last));
            chromosomes.add(chr);
        }
    }

    private Set<Match> at(String chr,int pos) {
        Set<Match> hits=new HashSet<>();
        for (Transcript tx:index.getOverlaps(new Interval(chr,pos,pos))) {
            int mark=tx.at(pos,explicitIntrons);
            if (mark!=0) hits.add(new Match(tx.gene,mark));
        }
        return hits;
    }
    private static Match onlyExon(Set<Match> hits) {
        Match exon=null;
        for (Match m:hits) if (m.mark==EXON) {
            if (exon!=null) return NONE;
            exon=m;
        }
        return exon==null?NONE:exon;
    }
    Match assign(String chr,int left,int right) {
        Set<Match> a=at(chr,left), b=left==right?a:at(chr,right);
        if (a.size()<=1 && b.size()<=1) {
            if (a.isEmpty() && b.isEmpty()) return NONE;
            if (a.isEmpty() || b.isEmpty()) {
                Match m=(a.isEmpty()?b:a).iterator().next();
                return new Match(m.gene,m.mark|OUTSIDE);
            }
            Match x=a.iterator().next(),y=b.iterator().next();
            return x.gene.equals(y.gene)?new Match(x.gene,x.mark|y.mark):NONE;
        }
        if (a.isEmpty() || b.isEmpty()) return NONE;
        Match x=onlyExon(a), y=onlyExon(b);
        return x!=NONE && x.equals(y)?x:NONE;
    }
}
