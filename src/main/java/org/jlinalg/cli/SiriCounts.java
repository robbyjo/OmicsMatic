/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.SiriAnnotation.Intron;

/** Indexed SIRI splice-boundary and intron-body counting on STAR alignments. */
final class SiriCounts {
    static final int FIELDS = 6;
    private final List<Intron> events;
    private final Map<String,Index> chromosomes = new HashMap<>();
    private final boolean paired;
    private final String lib;
    private final int length, anchor;
    final BitSet internalSplice = new BitSet();

    static final class Stats {
        long mapped, nonUnique, excludedCigar, excludedFlags, used, wrongLength, spliced, multiJunction, otherContigs;
    }

    SiriCounts(List<Intron> events, String layout, String lib, int length, int anchor) {
        this.events=events;
        this.paired=layout.equals("P");
        this.lib=lib;
        this.length=length;
        this.anchor=anchor;
        var groups=new HashMap<String,List<Integer>>();
        for (int i=0;i<events.size();i++) groups.computeIfAbsent(events.get(i).chromosome(),k->new ArrayList<>()).add(i);
        groups.forEach((name,rows)->chromosomes.put(name,new Index(rows)));
    }

    // High 32 bits hold a one-based coordinate. Low bits index the event in the original GTF order.
    private static int coord(long x) { return (int)(x >>> 32); }
    private static int lower(long[] a, int position) {
        int lo=0, hi=a.length;
        while (lo<hi) {
            int mid=(lo+hi)>>>1;
            if (coord(a[mid])<position) lo=mid+1;
            else hi=mid;
        }
        return lo;
    }
    private static void add(int[] counts,int index,int field) {
        int k=index*FIELDS+field;
        counts[k]=Math.incrementExact(counts[k]);
    }

    private final class Index {
        final long[] left, right;
        final int[] high;
        Index(List<Integer> rows) {
            left=new long[rows.size()];
            right=new long[rows.size()];
            high=new int[rows.size()];
            for (int i=0;i<rows.size();i++) {
                int index=rows.get(i);
                Intron intron=events.get(index);
                left[i]=((long)intron.start()<<32)|index;
                right[i]=((long)intron.end()<<32)|index;
            }
            Arrays.sort(left);
            Arrays.sort(right);
            int max=0;
            for (int i=0;i<left.length;i++)
                high[i]=max=Math.max(max,events.get((int)left[i]).end());
        }

        void boundary(long[] coords,int first,int last,int field,String strand,int[] counts) {
            for (int i=lower(coords,first);i<coords.length && coord(coords[i])<=last;i++) {
                int k=(int)coords[i];
                if (events.get(k).keyStrand().equals(strand)) add(counts,k,field);
            }
        }

        void inclusion(int start,int size,String strand,int[] counts) {
            if (size<2*anchor) return;
            int first=start+anchor, last=start+size-anchor;
            boundary(left,first,last,0,strand,counts);
            boundary(right,first-1,last-1,2,strand,counts);
        }

        void body(int start,String strand,int[] counts) {
            long end=start+(long)length-1;
            for (int i=lower(left,start+1)-1;i>=0 && high[i]>=end;i--) {
                int k=(int)left[i];
                Intron event=events.get(k);
                if (event.end()>=end && event.keyStrand().equals(strand)) add(counts,k,5);
            }
        }

        void internal(int point,String strand) {
            for (int i=lower(left,point)-1;i>=0 && high[i]>point;i--) {
                int k=(int)left[i];
                Intron event=events.get(k);
                if (event.end()>point && event.keyStrand().equals(strand)) internalSplice.set(k);
            }
        }

        void skip(int start,int end,String strand,int[] counts) {
            internal(start,strand);
            internal(end,strand);
            boundary(right,end,end,3,strand,counts);
            for (int i=lower(left,start);i<left.length && coord(left[i])==start;i++) {
                int k=(int)left[i];
                var event=events.get(k);
                if (event.keyStrand().equals(strand)) {
                    add(counts,k,1);
                    if (event.end()==end) add(counts,k,4);
                }
            }
        }
    }

    private String strand(int flag) throws IOException {
        if (lib.equals("unstrand")) return "unstrand";
        boolean reverse=(flag&16)!=0;
        if (paired) {
            if ((flag&192)==0 || (flag&192)==192) throw new IOException("Expected exactly one first/second mate flag");
            if ((flag&128)!=0) reverse=!reverse;
        }
        return reverse==lib.equals("first") ? "+" : "-";
    }

    void accept(SAMRecord record, int[] counts, Stats stats) throws IOException {
        if (record.getReadUnmappedFlag()) return;
        stats.mapped++;
        Integer nh=record.getIntegerAttribute("NH");
        if (nh==null) throw new IOException("Missing integer NH. Supply STAR alignments with NH tags");
        if (nh!=1) { stats.nonUnique++; return; }
        Cigar cigar=record.getCigar();
        for (var part:cigar.getCigarElements()) {
            switch(part.getOperator()) {
                case D,H,S,I -> { stats.excludedCigar++; return; }
                default -> { }
            }
        }
        int flag=record.getFlags();
        // SIRI tests the decimal flag against the literal string "0,16" for single reads.
        if (paired ? (flag&2)==0 : !"0,16".contains(Integer.toString(flag))) {
            stats.excludedFlags++;
            return;
        }
        int n=cigar.numCigarElements();
        if (n%2==0) throw new IOException("Expected M or alternating M/N CIGAR blocks ending in M");
        for (int i=0;i<n;i++) {
            var part=cigar.getCigarElement(i);
            if (part.getLength()<1 || part.getOperator()!=(i%2==0 ? CigarOperator.M : CigarOperator.N))
                throw new IOException("Use STAR CIGAR M or M(NM)*. Recheck alignment encoding");
        }
        String strand=strand(flag);
        stats.used++;
        if (cigar.getReadLength()!=length) stats.wrongLength++;
        if (n>1) stats.spliced++;
        if (n>3) stats.multiJunction++;
        Index index=chromosomes.get(record.getReferenceName());
        if (index==null) { stats.otherContigs++; return; }
        int start=record.getAlignmentStart();
        if (start<=0 || start+(long)cigar.getReferenceLength()>Integer.MAX_VALUE)
            throw new IOException("Alignment coordinate exceeds supported bounds");
        if (n==1) {
            index.inclusion(start,cigar.getCigarElement(0).getLength(),strand,counts);
            index.body(start,strand,counts);
            return;
        }
        for (int i=1;i<n;i+=2) {
            int before=cigar.getCigarElement(i-1).getLength();
            int after=cigar.getCigarElement(i+1).getLength();
            int gap=start+before, next=gap+cigar.getCigarElement(i).getLength();
            if (before>=anchor && after>=anchor) index.skip(gap,next-1,strand,counts);
            // Each junction contributes both flanking blocks, including repeated interior blocks.
            index.inclusion(start,before,strand,counts);
            index.inclusion(next,after,strand,counts);
            start=next;
        }
    }

    Stats count(Path file, int[] counts) throws IOException {
        Arrays.fill(counts,0);
        Stats stats=new Stats();
        try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).open(file)) {
            if (reader.type()!=SamReader.Type.BAM_TYPE && reader.type()!=SamReader.Type.SAM_TYPE)
                throw new IOException("Provide a local STAR SAM or BAM");
            for (SAMRecord record:reader) accept(record,counts,stats);
        }
        if (stats.used==stats.otherContigs)
            throw new IOException("No eligible alignments on annotated intron contigs. Check build, names, --read and NH");
        for (int i=0;i<events.size();i++) {
            if (events.get(i).strands().contains("+")) continue;
            int base=i*FIELDS;
            for (int j=base;j<base+2;j++) {
                int spare=counts[j];
                counts[j]=counts[j+2];
                counts[j+2]=spare;
            }
        }
        return stats;
    }
}
