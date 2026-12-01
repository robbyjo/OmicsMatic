/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.DataFormatException;
import java.util.zip.Inflater;
import static org.jlinalg.cli.NextflowFiles.utf8;

/** Native census for original2.3.4's zlib, layout2, unphased, diploid8-bit path. */
final class BoltLmmWorkflowBgen {
    private BoltLmmWorkflowBgen() { }
    private static long u32(RandomAccessFile in) throws IOException { return Integer.toUnsignedLong(Integer.reverseBytes(in.readInt())); }
    private static int u16(RandomAccessFile in) throws IOException { return Short.toUnsignedInt(Short.reverseBytes(in.readShort())); }
    private static int bounded(long n,int maximum) throws IOException { if(n<0 || n>maximum)throw new IOException("Complete BGEN count/string/block exceeds capacity");return (int)n; }
    private static String text(RandomAccessFile in,int length,BoltLmmWorkflowInputs.Budget budget) throws IOException {
        bounded(length,budget.limits.lineBytes());byte[] bytes=new byte[length];in.readFully(bytes);budget.bytes(length);String s=utf8(bytes);
        if(s.isEmpty() || s.indexOf('\0')>=0 || s.chars().anyMatch(c->c<=32))throw new IOException("BGEN identifier/allele is empty or contains whitespace/NUL");return s;
    }
    static void read(Path file,BoltLmmWorkflowInputs.Budget budget,int[] indices,
                     List<BoltLmmWorkflowInputs.Sample> samples,double minMaf,double minInfo,
                     List<BoltLmmWorkflowInputs.Variant> variants) throws IOException {
        try(var in=new RandomAccessFile(file.toFile(),"r")) {
            long offset=u32(in),header=u32(in),count=u32(in),n=u32(in);byte[] magic=new byte[4];in.readFully(magic);
            if(!Arrays.equals(magic,new byte[]{'b','g','e','n'}) && !Arrays.equals(magic,new byte[4]))throw new IOException("Invalid BGEN magic");
            if(header<20 || header>offset || offset+4>in.length() || n!=indices.length)throw new IOException("BGEN header/sample dimensions differ");
            if(count>budget.limits.variants()-variants.size())throw new IOException("Complete BGEN variant population exceeds capacity");
            in.seek(header);long flags=u32(in);int layout=(int)((flags>>>2)&15),compression=(int)(flags&3);
            if(layout!=2 || compression!=1)throw new BoltLmmWorkflowData.Unavailable("The native original2.3.4 BGEN audit requires layout2 zlib probabilities; layout1, uncompressed and Zstd profiles have no qualified native census here. Supply the supported original inputs explicitly; no format/runtime substitution");
            in.seek(offset+4);budget.bytes(offset+4);
            for(long record=0;record<count;record++) {
                budget.row();String snp=text(in,u16(in),budget),rs=text(in,u16(in),budget),chr=text(in,u16(in),budget);
                int bp=bounded(u32(in),Integer.MAX_VALUE);if(u16(in)!=2)throw new BoltLmmWorkflowData.Unavailable("Original2.3.4 requires biallelic BGEN variants");
                String a1=text(in,bounded(u32(in),budget.limits.lineBytes()),budget),a0=text(in,bounded(u32(in),budget.limits.lineBytes()),budget);
                int compressed=bounded(u32(in),budget.limits.lineBytes()),decoded=bounded(u32(in),budget.limits.lineBytes());
                if(compressed<4)throw new IOException("Truncated BGEN probability block");byte[] packed=new byte[compressed-4];in.readFully(packed);budget.bytes(packed.length);
                byte[] raw=new byte[decoded];Inflater inflater=new Inflater();
                try {
                    inflater.setInput(packed);int read=0;
                    while(read<raw.length) {int got=inflater.inflate(raw,read,raw.length-read);if(got==0)break;read+=got;}
                    if(read!=decoded || !inflater.finished() || inflater.getRemaining()!=0)throw new IOException("BGEN zlib block is incomplete or has trailing data");
                }catch(DataFormatException invalid){throw new IOException("Invalid BGEN zlib probability block",invalid);}finally{inflater.end();}
                budget.bytes(raw.length);int sampleCount=indices.length;
                if(decoded!=10+3L*sampleCount || little(raw,0)!=sampleCount || (raw[4]&255)!=2 || raw[5]!=0)throw new IOException("BGEN probability dimensions/alleles differ");
                if(raw[6]!=2 || raw[7]!=2 || raw[8+sampleCount]!=0 || raw[9+sampleCount]!=8)
                    throw new BoltLmmWorkflowData.Unavailable("Original2.3.4 BGEN path requires diploid, unphased8-bit probabilities; phased/haploid or other bit widths require a different explicit tool profile");
                double sum=0,variance=0;int called=0;int start=10+sampleCount;
                for(int i=0;i<sampleCount;i++) {
                    int status=raw[8+i]&255;
                    if(status!=2 && status!=130)throw new IOException("BGEN ploidy/missingness byte differs from original2.3.4's2/130 contract");
                    if(status==130)continue;int first=raw[start+2*i]&255,second=raw[start+2*i+1]&255;
                    if(first+second>255)throw new IOException("Negative implied BGEN probability; no clamping");
                    double p11=first/255.0,p10=second/255.0,dosage=2*p11+p10;
                    sum+=dosage;variance+=4*p11+p10-dosage*dosage;called++;
                }
                double theta=sum/(2*called),info=theta==0 || theta==1?1:1-variance/(2*called*theta*(1-theta));
                var v=new BoltLmmWorkflowInputs.Variant();v.format="bgen";v.index=variants.size();v.id=rs.equals(".")?snp:rs;
                v.chromosome=BoltLmmWorkflowInputs.chrom(chr);v.position=bp;v.a1=a1;v.a0=a0;v.info=info;
                if(called==0 || Math.min(theta,1-theta)<minMaf || info<minInfo)v.reason="source-bgen-maf-info-or-empty-exclusion";
                double selected=0;int selectedCount=0;
                for(int i=0;i<sampleCount;i++)if(indices[i]>=0 && samples.get(indices[i]).used()) {
                    selectedCount++;
                    selected+=(raw[8+i]&255)==130?2*theta:2*((raw[start+2*i]&255)/255.0)+(raw[start+2*i+1]&255)/255.0;
                }
                if(selectedCount==0)throw new IOException("No BGEN samples match the complete retained PLINK cohort");
                v.freq=selected/(2*selectedCount);v.missing=0;variants.add(v);
            }
            if(in.getFilePointer()!=in.length())throw new IOException("Extra bytes after complete declared BGEN population");
        }
    }
    private static long little(byte[] bytes,int offset) {
        return Integer.toUnsignedLong((bytes[offset]&255)|((bytes[offset+1]&255)<<8)|((bytes[offset+2]&255)<<16)|((bytes[offset+3]&255)<<24));
    }
}
