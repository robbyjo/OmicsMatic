/* Copyright (C) 2026 JLinAlg contributors.
 * Source behavior: HiC-Pro v3.1.0 mapped_2hic_fragments.py,
 * Copyright 2015 Institut Curie; Nicolas Servant and Eric Viara.
 * The original file permits GPL version 2 or 3; this implementation uses GPL version 3.
 * SPDX-License-Identifier: GPL-3.0-only
 */
package org.jlinalg.omics.contact;

import java.io.*;
import java.util.*;
import htsjdk.samtools.SAMRecord;

/** Source-specific post-mapping classifier. Does not align, deduplicate or normalize contacts.
 * Coordinates are zero based; referenceLength includes reference-consuming CIGAR D and N.
 * Source bx Interval equality compares coordinates, even across chromosomes. That behavior,
 * strict tied-position ordering and filtering precedence are deliberately retained.
 */
public final class HicProRestrictionClassifier {
    private HicProRestrictionClassifier() { }

    public enum Kind { VI, DE, RE, SC, SI, FILT, DUMP }
    public record Settings(Long minInsert,Long maxInsert,Long minFragment,Long maxFragment,Long minCisDistance) { }
    public record Fragment(String chromosome,int start,int end,String name) {
        public Fragment {
            Objects.requireNonNull(chromosome);Objects.requireNonNull(name);
            if(start<0||end<start)throw new IllegalArgumentException("Require source-compatible nonnegative BED intervals");
        }
    }
    public record Read(String name,String chromosome,int referenceId,int start,int referenceLength,boolean reverse,boolean unmapped) {
        public Read {
            Objects.requireNonNull(name);
            if(!unmapped&&(chromosome==null||referenceId<0||start<0||referenceLength<1||(long)start+referenceLength>Integer.MAX_VALUE))
                throw new IllegalArgumentException("Mapped read lacks a complete source-compatible reference interval");
            if(unmapped&&(referenceId!=-1||start!=-1||referenceLength!=0))
                throw new IllegalArgumentException("Unmapped reads retaining coordinates need a separate source contract; no coordinate repair");
        }
        public static Read fromSam(SAMRecord read) {
            if(read.getReadUnmappedFlag()) {
                if(read.getReferenceIndex()!=SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX||read.getAlignmentStart()!=SAMRecord.NO_ALIGNMENT_START)
                    throw new IllegalArgumentException("Unmapped source record retains coordinates; do not clear them");
                return new Read(read.getReadName(),null,-1,-1,0,read.getReadNegativeStrandFlag(),true);
            }
            return new Read(read.getReadName(),read.getReferenceName(),read.getReferenceIndex(),Math.subtractExact(read.getAlignmentStart(),1),read.getCigar().getReferenceLength(),read.getReadNegativeStrandFlag(),false);
        }
        public long fivePrime(){if(unmapped)throw new IllegalStateException("Unmapped read has no five-prime position");return reverse?(long)start+referenceLength-1:start;}
        public long midpoint(){if(unmapped)throw new IllegalStateException("Unmapped read has no midpoint");return(long)start+referenceLength/2;}
    }
    public record Lookup(Fragment fragment,int overlaps) {
        public Lookup {if(overlaps<0||(overlaps==1)!=(fragment!=null))throw new IllegalArgumentException("Unique overlap and fragment must agree");}
    }
    public record Outcome(Kind kind,Long insertSize,Long cisDistance,String orientation,Lookup first,Lookup second,
                          boolean sourceEqualFragmentCoordinatesAcrossChromosomes) { }

    /** Complete index; overlapping/duplicate intervals remain distinct, so ambiguous hits are not selected. */
    public static final class Index {
        private record Chromosome(List<Fragment> fragments,int[] maximumEnd) { }
        private final Map<String,Chromosome> chromosomes;
        private final List<Long> malformedBedLines;
        private final long physicalLines;
        public Index(List<Fragment> fragments) {this(fragments,List.of(),fragments.size());}
        private Index(List<Fragment> fragments,List<Long> malformed,long lines) {
            var grouped=new LinkedHashMap<String,List<Fragment>>();
            for(var f:fragments)grouped.computeIfAbsent(f.chromosome(),k->new ArrayList<>()).add(f);
            var built=new HashMap<String,Chromosome>();
            for(var entry:grouped.entrySet()) {
                var list=entry.getValue();list.sort(Comparator.comparingInt(Fragment::start));int[] maximumEnd=new int[list.size()];int end=0;
                for(int i=0;i<list.size();i++){end=Math.max(end,list.get(i).end());maximumEnd[i]=end;}
                built.put(entry.getKey(),new Chromosome(List.copyOf(list),maximumEnd));
            }
            chromosomes=Map.copyOf(built);malformedBedLines=List.copyOf(malformed);physicalLines=lines;
        }
        public List<Long> malformedBedLines(){return malformedBedLines;}
        public long physicalLines(){return physicalLines;}
        public Lookup lookup(Read read) {
            if(read.unmapped())return new Lookup(null,0);
            var c=chromosomes.get(read.chromosome());if(c==null)return new Lookup(null,0);
            long position=read.midpoint();var fragments=c.fragments();int lo=0,hi=fragments.size();
            while(lo<hi){int mid=(lo+hi)>>>1;if(fragments.get(mid).start()<=position)lo=mid+1;else hi=mid;}
            Fragment found=null;int count=0;
            for(int i=lo-1;i>=0&&c.maximumEnd()[i]>position;i--){var f=fragments.get(i);if(f.start()<=position&&position<f.end()){found=f;count=Math.incrementExact(count);}}
            return new Lookup(count==1?found:null,count);
        }
        /** Mirrors tab-separated BED parsing: short lines are retained in a warning ledger and skipped.
         * Invalid coordinates fail. Bounds apply to the entire physical input, including malformed lines.
         */
        public static Index readBed(Reader input,long maximumLines,int maximumLineCharacters,long maximumCharacters)throws IOException {
            if(maximumLines<1||maximumLineCharacters<1||maximumCharacters<1)throw new IllegalArgumentException("Declare whole-input capacities");
            var fragments=new ArrayList<Fragment>();var malformed=new ArrayList<Long>();long lines=0,characters=0;var row=new StringBuilder();
            var reader=input instanceof BufferedReader b?b:new BufferedReader(input);int ch;
            while((ch=reader.read())!=-1) {
                if(++characters>maximumCharacters)throw new IOException("Complete BED decoded-character capacity exceeded; no truncation");
                if(ch=='\r'||ch=='\n') {
                    if(ch=='\r'){reader.mark(1);int next=reader.read();if(next=='\n'){if(++characters>maximumCharacters)throw new IOException("Complete BED character capacity exceeded");}else if(next!=-1)reader.reset();}
                    if(++lines>maximumLines)throw new IOException("Complete BED physical-line capacity exceeded");parse(row.toString(),lines,fragments,malformed);row.setLength(0);
                }else{if(row.length()>=maximumLineCharacters)throw new IOException("Complete BED line capacity exceeded");row.append((char)ch);}
            }
            if(!row.isEmpty()){if(++lines>maximumLines)throw new IOException("Complete BED physical-line capacity exceeded");parse(row.toString(),lines,fragments,malformed);}
            return new Index(fragments,malformed,lines);
        }
        private static void parse(String line,long number,List<Fragment> fragments,List<Long> malformed)throws IOException {
            String[] fields=line.split("\t",-1);if(fields.length<4){malformed.add(number);return;}
            try {fragments.add(new Fragment(fields[0],integer(fields[1]),integer(fields[2]),pythonStrip(fields[3])));}
            catch(IllegalArgumentException error){throw new IOException("Invalid source BED coordinates at physical line "+number,error);}
        }
    }
    private static int integer(String value) {
        String s=pythonStrip(value);if(!s.matches("[+-]?\\p{Nd}+(?:_\\p{Nd}+)*"))throw new NumberFormatException("Invalid source integer");return Integer.parseInt(s.replace("_",""));
    }
    private static String pythonStrip(String value) {
        int first=0,last=value.length();while(first<last&&space(value.codePointAt(first)))first+=Character.charCount(value.codePointAt(first));
        while(last>first&&space(value.codePointBefore(last)))last-=Character.charCount(value.codePointBefore(last));return value.substring(first,last);
    }
    private static boolean space(int c){return Character.isWhitespace(c)||Character.isSpaceChar(c)||c==0x85;}
    private static boolean before(Read a,Read b){return a.referenceId()==b.referenceId()?a.fivePrime()<b.fivePrime():a.referenceId()<b.referenceId();}
    private static boolean filtered(Fragment f,Settings s){if(f==null)return false;long length=(long)f.end()-f.start();return s.minFragment()!=null&&length<s.minFragment()||s.maxFragment()!=null&&length>s.maxFragment();}
    private static boolean sameSourceInterval(Fragment a,Fragment b){return a.start()==b.start()&&a.end()==b.end();}

    /** r1/r2 are the source's declared first and second mate, without sorting, renaming or deduplication. */
    public static Outcome classify(Read r1,Read r2,Index index,Settings settings) {
        Objects.requireNonNull(r1);Objects.requireNonNull(r2);Objects.requireNonNull(index);Objects.requireNonNull(settings);
        if(!r1.name().equals(r2.name()))throw new IllegalArgumentException("Mate IDs differ; no identifier repair");
        Lookup first=index.lookup(r1),second=index.lookup(r2);Fragment a=first.fragment(),b=second.fragment();
        if(a==null&&b==null)return new Outcome(Kind.DUMP,null,null,null,first,second,false);
        boolean ordered=before(r1,r2);Read left=ordered?r1:r2,right=ordered?r2:r1;Fragment leftFragment=ordered?a:b,rightFragment=ordered?b:a;
        Kind type=null;boolean coordinateEqualityAcrossChromosomes=false;Long size=null,cis=null;
        if(!r1.unmapped()&&!r2.unmapped()) {
            if(r1.referenceId()==r2.referenceId())cis=Math.abs(r1.fivePrime()-r2.fivePrime());
            if(a!=null&&b!=null) {
                if(sameSourceInterval(a,b)) {
                    coordinateEqualityAcrossChromosomes=r1.referenceId()!=r2.referenceId();
                    if(left.reverse()&&!right.reverse())type=Kind.SC;
                    else if(!left.reverse()&&right.reverse())type=Kind.DE;
                }else if(r1.referenceId()==r2.referenceId()&&(a.start()<b.start()?b.start()==a.end():a.start()==b.end()))type=Kind.RE;
                else type=Kind.VI;
            }
            if(type==Kind.DE||type==Kind.RE)size=right.fivePrime()-left.fivePrime();
            else if(type==Kind.SC)size=left.fivePrime()-leftFragment.start()+(long)rightFragment.end()-right.fivePrime();
            else if(type==Kind.VI)size=(left.reverse()?left.fivePrime()-leftFragment.start():leftFragment.end()-left.fivePrime())+(right.reverse()?right.fivePrime()-rightFragment.start():rightFragment.end()-right.fivePrime());
        }else type=Kind.SI;
        if(filtered(a,settings)||filtered(b,settings))type=Kind.FILT;
        if(size!=null&&(settings.minInsert()!=null&&size<settings.minInsert()||settings.maxInsert()!=null&&size>settings.maxInsert()))type=Kind.FILT;
        if(type==Kind.VI&&settings.minCisDistance()!=null&&cis!=null&&cis<settings.minCisDistance())type=Kind.FILT;
        if(type==null)type=Kind.DUMP;
        String orientation=type==Kind.VI?(left.reverse()?"R":"F")+(right.reverse()?"R":"F"):null;
        return new Outcome(type,size,cis,orientation,first,second,coordinateEqualityAcrossChromosomes);
    }
}
