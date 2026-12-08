/* SPDX-License-Identifier: GPL-3.0-only
 * Based on IBIS 1.20.9 by Daniel Seidman and the Williams Lab (GPL-3.0).
 */
package org.jlinalg.ibis;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

/** Phase-free detection on chromosome-aligned 64-marker windows. */
public final class IbisDetector {
    private IbisDetector() {}

    public record Threshold(int markers, float minCm, float errorRate) {
        public Threshold {
            if (markers < 1 || !Float.isFinite(minCm) || minCm < 0 ||
                    !Float.isFinite(errorRate) || errorRate < 0 || errorRate > 1)
                throw new IllegalArgumentException("Use positive marker counts, nonnegative cM and error rates in [0,1].");
        }
    }
    public record Options(Threshold ibd1, Threshold ibd2, Threshold hbd) {}
    public record Call(int person1, int person2, String chromosome, int firstBp, int lastBp,
                       String type, float firstCm, float lastCm, int markers, int errors) {
        public float lengthCm() { return lastCm-firstCm; }
        public float density() { return (float)errors/markers; }
    }
    @FunctionalInterface public interface Sink { void emit(Call segment) throws IOException; }

    /** Packed chromosome, with zero padding after the last real marker like IBIS. */
    public static final class Chromosome {
        private final String name;
        private final int[] bp;
        private final float[] cm, capped;
        private final long[][] hom0, hom1, missing;
        public Chromosome(String name,int samples,int markers) {
            if (samples<1||markers<1) throw new IllegalArgumentException("Empty genotype dimensions.");
            this.name=name;
            int windows=(int)((markers+63L)/64);
            long bytes=24L*samples*windows+12L*markers+96L*samples;
            var machine=Runtime.getRuntime();
            long available=machine.maxMemory()-(machine.totalMemory()-machine.freeMemory());
            if (bytes>available*0.70)
                throw new IllegalArgumentException("Chromosome bit matrices exceed available Java memory. Subset samples, increase -Xmx or run ibis original.");
            bp=new int[markers];cm=new float[markers];capped=new float[markers];
            hom0=new long[samples][windows];hom1=new long[samples][windows];missing=new long[samples][windows];
        }
        public void add(int index,int position,float geneticPosition,float maxGap,byte[] packed) {
            bp[index]=position;cm[index]=geneticPosition;
            if (index==0) capped[index]=geneticPosition;
            else {
                if (position<bp[index-1] || geneticPosition<cm[index-1])
                    throw new IllegalArgumentException("BIM physical and genetic positions must be nondecreasing within chromosome "+name);
                float previous=capped[index-1];
                capped[index]=Math.min(previous+maxGap,previous+(geneticPosition-cm[index-1]));
            }
            int w=index>>>6;
            long bit=1L<<(index&63);
            for (int i=0;i<hom0.length;i++) {
                switch ((packed[i>>>2]>>>((i&3)*2))&3) {
                    case 0 -> hom0[i][w]|=bit;
                    case 1 -> missing[i][w]|=bit;
                    case 3 -> hom1[i][w]|=bit;
                    default -> { /* Heterozygous: both homozygous bits remain clear. */ }
                }
            }
        }
    }

    private record Span(int first,int last,int missing,int errors,int trailingMissing,int trailingIbd1,String type) {}
    /** Only an error-free window advances the confirmed endpoint. */
    private static final class Track {
        int first=-1,last=-100,errors,missing,trailingErrors,trailingIbd1,trailingMissing;
        boolean adjacentIbd2;
        final String type;
        Track(String type){this.type=type;}
        void begin(int position) {
            first=position;trailingErrors=0;trailingIbd1=0;errors=0;missing=0;trailingMissing=0;adjacentIbd2=false;
        }
        void accept(int position,int observedErrors,int ibd1Errors,int missingCount) {
            if (observedErrors==0) {
                last=position;errors+=trailingErrors;missing+=trailingMissing+missingCount;
                trailingErrors=0;trailingIbd1=0;trailingMissing=0;
            } else {
                trailingErrors+=observedErrors;trailingIbd1+=ibd1Errors;trailingMissing+=missingCount;
            }
        }
        Span snapshot(){return new Span(first,last,missing,errors,trailingMissing,trailingIbd1,type);}
        Span finish(Threshold threshold,float[] capped) {
            Span result=null;
            if (first>=0 && last>first && (adjacentIbd2 || (last-first-missing>=threshold.markers()-1
                    && capped[last]-capped[first]>threshold.minCm()))) result=snapshot();
            first=-1;last=-100;errors=0;missing=0;adjacentIbd2=false;
            return result;
        }
        Span next(int start,int end,int count,int ibd1Errors,int misses,int limit,Threshold threshold,float[] capped) {
            if (count>=limit) return finish(threshold,capped);
            if (count!=0) {
                if (first<0) return null;
                // Archived density uses the exclusive interval length and omits pending-window missingness.
                if ((float)(errors+trailingErrors+count)/(end-first-missing-misses)>threshold.errorRate())
                    return finish(threshold,capped);
            } else if (first<0) begin(start);
            accept(end,count,ibd1Errors,misses);
            return null;
        }
    }

    private static void endIbd2(Span two,Track one,int windowMissing,List<Span> out) {
        if(two==null) return;
        if(one.first>=0 && two.first>one.first) {
            int tail=one.trailingMissing;
            int leftMissing=one.missing+tail-(two.missing+two.trailingMissing-windowMissing);
            int rightMissing=one.missing-leftMissing-two.missing;
            // IBIS marks the previous flank when IBS0 errors cannot be individually attributed.
            one.errors=-1;
            one.accept(two.first,0,0,0);
            one.missing=leftMissing;
            int leftEnd=one.last;
            out.add(one.snapshot());
            one.begin(two.last);
            one.accept(leftEnd,0,0,0);
            one.trailingMissing=tail;one.errors=two.trailingIbd1;one.missing=rightMissing;
        } else one.begin(two.last);
        one.adjacentIbd2=true;
        out.add(two);
    }
    /** Calls are emitted once per chromosome and pair; a negative second person denotes HBD. */
    public static void detect(Chromosome c,Options o,Sink sink) throws IOException {
        for(int a=0;a<c.hom0.length;a++) {
            for(int b=a+1;b<c.hom0.length;b++) {
                Track one=new Track("IBD1"),two=new Track("IBD2");
                var spans=new ArrayList<Span>();
                for(int w=0;w<c.hom0[a].length;w++) {
                    int start=w*64,end=Math.min(start+63,c.bp.length-1);
                    long unavailable=c.missing[a][w]|c.missing[b][w];
                    int misses=Long.bitCount(unavailable);
                    int opposing=Long.bitCount((c.hom0[a][w]&c.hom1[b][w])|(c.hom1[a][w]&c.hom0[b][w]));
                    if(o.ibd2()!=null) {
                        int discordant=opposing>=2?3:Long.bitCount(~unavailable&
                                ((c.hom0[a][w]^c.hom0[b][w])|(c.hom1[a][w]^c.hom1[b][w])));
                        endIbd2(two.next(start,end,discordant,opposing,misses,3,o.ibd2(),c.capped),one,misses,spans);
                    }
                    Span ended=one.next(start,end,opposing,opposing,misses,2,o.ibd1(),c.capped);
                    if(ended!=null)spans.add(ended);
                }
                if(o.ibd2()!=null)endIbd2(two.finish(o.ibd2(),c.capped),one,0,spans);
                Span ended=one.finish(o.ibd1(),c.capped);
                if(ended!=null)spans.add(ended);
                for(Span s:spans)emit(c,a,b,s,sink);
            }
            if(o.hbd()!=null) {
                Track h=new Track("HBD");
                for(int w=0;w<c.hom0[a].length;w++) {
                    int start=w*64,end=Math.min(start+63,c.bp.length-1);
                    int het=Long.bitCount(~(c.hom0[a][w]|c.hom1[a][w]|c.missing[a][w]));
                    emit(c,a,-1,h.next(start,end,het,het,Long.bitCount(c.missing[a][w]),3,o.hbd(),c.capped),sink);
                }
                emit(c,a,-1,h.finish(o.hbd(),c.capped),sink);
            }
        }
    }
    private static void emit(Chromosome c,int a,int b,Span s,Sink sink) throws IOException {
        if(s!=null)sink.emit(new Call(a,b,c.name,c.bp[s.first],c.bp[s.last],s.type,c.cm[s.first],c.cm[s.last],
                                      s.last-s.first+1-s.missing,s.errors));
    }
}
