/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.variant.variantcontext.VariantContext;
import java.io.IOException;
import java.util.*;

/** Full-span observations on primitive known alleles, indexed by input ALT identity. */
final class FreeBayesAlleleProjection {
    private FreeBayesAlleleProjection() {}
    static final class Reference {
        private final IndexedFastaSequenceFile fasta;
        private String cached;
        private int first;
        private byte[] bases=new byte[0];
        Reference(IndexedFastaSequenceFile fasta) {this.fasta=fasta;}
        boolean matches(SAMSequenceRecord seq) {
            return fasta.getIndex().hasIndexEntry(seq.getSequenceName()) &&
                fasta.getIndex().getIndexEntry(seq.getSequenceName()).getSize()==seq.getSequenceLength();
        }
        char base(SAMSequenceRecord seq,int position) {
            String chr=seq.getSequenceName();
            if(!chr.equals(cached) || position<first || position-first>=bases.length) {
                first=1+((position-1)/65536)*65536;
                long last=Math.min((long)seq.getSequenceLength(),first+65535L);
                bases=fasta.getSubsequenceAt(chr,first,last).getBases();cached=chr;
            }
            return (char)(bases[position-first]&0xDF);
        }
    }

    static final class Counts {
        final long[] fwd,rev;
        long other,partial;
        Counts(int alternatives){fwd=new long[alternatives+1];rev=new long[alternatives+1];}
        long full(){return Arrays.stream(fwd).sum()+Arrays.stream(rev).sum()+other;}
    }

    static final class Target {
        final String contig,id,ref;
        final int start,end;
        final List<String> alleles;
        private final Map<String,Integer> coding=new HashMap<>();
        private final Set<Indel> indels=new HashSet<>();
        private final SAMSequenceRecord seq;
        String reason;

        Target(VariantContext v,SAMSequenceRecord seq,Reference genome) throws IOException {
            this.seq=seq;contig=v.getContig();start=v.getStart();id=v.getID();
            ref=v.getReference().getDisplayString().toUpperCase(Locale.ROOT);
            alleles=v.getAlternateAlleles().stream().map(a->a.getDisplayString().toUpperCase(Locale.ROOT)).toList();
            if(alleles.isEmpty()) throw new IOException("Known VCF target has no ALT at "+contig+":"+start);
            long last=(long)start+ref.length()-1;
            if(last>seq.getSequenceLength()) throw new IOException("VCF REF extends beyond "+contig+":"+start);
            for(int i=0;i<ref.length();i++)
                if(ref.charAt(i)!=genome.base(seq,start+i)) throw new IOException("VCF REF differs from FASTA at "+contig+":"+start);
            boolean hasIndel=false;
            for(String a:alleles) {
                if(!acgt(a) || !acgt(ref)) { reason="symbolic or ambiguous input allele"; break; }
                if(ref.length()==1 && a.length()==1 && !a.equals(ref)) continue;
                boolean insertion=ref.length()==1 && a.length()>1 && ref.charAt(0)==a.charAt(0);
                boolean deletion=ref.length()>1 && a.length()==1 && ref.charAt(0)==a.charAt(0);
                if(!insertion && !deletion) { reason="input MNP or complex allele requires vcflib decomposition"; break; }
                hasIndel=true;
                String motif=insertion?a.substring(1):ref.substring(1);
                Indel event=normalize(genome,seq,start,motif,insertion);
                if(event.anchor()!=start) { reason="input indel is shiftable to an earlier reference anchor"; break; }
                indels.add(event);
            }
            if(hasIndel && last==seq.getSequenceLength()) reason="indel has no following reference flank";
            end=(int)(last+(hasIndel && last<seq.getSequenceLength()?1:0));
            if(reason==null) {
                String flank=hasIndel?String.valueOf(genome.base(seq,end)):"";
                coding.put(ref+flank,0);
                for(int j=0;j<alleles.size();j++) coding.put(alleles.get(j)+flank,j+1);
            }
        }

        void observe(SAMRecord r,Reference genome,Counts count) {
            if(r.getAlignmentStart()>start || r.getAlignmentEnd()<end) {count.partial++;return;}
            byte[] bases=r.getReadBases();
            int cursor=r.getAlignmentStart(),q=0;
            StringBuilder hap=new StringBuilder(end-start+2);
            boolean left=false,right=false;
            for(var el:r.getCigar().getCigarElements()) {
                int n=el.getLength();
                var op=el.getOperator();
                if(op==CigarOperator.M || op==CigarOperator.EQ || op==CigarOperator.X) {
                    int from=Math.max(start,cursor),to=Math.min(end,cursor+n-1);
                    for(int g=from;g<=to;g++) hap.append((char)(bases[q+g-cursor]&0xDF));
                    left|=from<=start && to>=start;
                    right|=from<=end && to>=end;
                } else if(op==CigarOperator.I || op==CigarOperator.D) {
                    int anchor=cursor-1;
                    boolean insertion=op==CigarOperator.I;
                    boolean nearSnp=start==end && anchor+(insertion?0:n)>=start;
                    boolean mightShiftIndel=!indels.isEmpty() && anchor!=start && possibleLength(n,insertion);
                    if(anchor>0 && (nearSnp || mightShiftIndel)) {
                        StringBuilder motif=new StringBuilder(n);
                        for(int j=0;j<n;j++) motif.append(insertion?(char)(bases[q+j]&0xDF):genome.base(seq,cursor+j));
                        Indel shifted=normalize(genome,seq,anchor,motif.toString(),insertion);
                        if(nearSnp && shifted.anchor()!=anchor && shifted.anchor()<=start ||
                           mightShiftIndel && indels.contains(shifted)) {
                            reason="indel realignment may change this target; original caller required";return;
                        }
                    }
                    // FreeBayes attaches an indel to its preceding base. That observation
                    // cannot support a single-base reference or alternate at the anchor.
                    if(start==end && anchor==start) {count.partial++;return;}
                    if(op==CigarOperator.I && start<=anchor && anchor<end)
                        for(int j=0;j<n;j++) hap.append((char)(bases[q+j]&0xDF));
                } else if(op==CigarOperator.N && cursor<=end && cursor+n>start) {
                    count.partial++;return;
                }
                if(op.consumesReferenceBases()) cursor+=n;
                if(op.consumesReadBases()) q+=n;
            }
            if(!left || !right || !acgt(hap)) {count.partial++;return;}
            Integer allele=coding.get(hap.toString());
            if(allele==null) count.other++;
            else (r.getReadNegativeStrandFlag()?count.rev:count.fwd)[allele]++;
        }

        private boolean possibleLength(int length,boolean insertion) {
            for(var event:indels) if(event.insertion()==insertion && event.motif().length()==length)return true;
            return false;
        }
    }

    private record Indel(int anchor,String motif,boolean insertion) {}
    private static Indel normalize(Reference genome,SAMSequenceRecord seq,int anchor,String motif,boolean insertion) {
        int offset=0,n=motif.length();
        while(anchor>1) {
            int last=(offset+n-1)%n;
            if(genome.base(seq,anchor)!=motif.charAt(last))break;
            offset=last;anchor--;
        }
        return new Indel(anchor,motif.substring(offset)+motif.substring(0,offset),insertion);
    }
    private static boolean acgt(CharSequence bases) {
        if(bases.length()==0) return false;
        for(int i=0;i<bases.length();i++) if("ACGT".indexOf(bases.charAt(i))<0)return false;
        return true;
    }
}
