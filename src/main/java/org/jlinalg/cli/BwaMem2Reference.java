/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Original nt4, ambiguity, packed-reference and .0123 layouts: BWA-MEM2
 * bntseq.cpp/FMI_search.cpp, MIT. Original notices: org/jlinalg/omics/bwa-mem2/. */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Native complete original-reference/.ann/.amb/.pac/.0123 audit, including original seeded ambiguity filler. */
final class BwaMem2Reference {
    private BwaMem2Reference() { }
    record Limits(long fileBytes,long decodedBytes,int lineBytes,long bases,int contigs,int ambiguityRuns) {
        Limits {if(fileBytes<1||decodedBytes<1||lineBytes<1||bases<1||bases>0x7fffffffffL||contigs<1||ambiguityRuns<1)throw new IllegalArgumentException("Positive whole-reference capacities within the original index range required");}
    }
    record Contig(String name,String sourceComment,long offset,long length,int ambiguityRuns) { }
    record Ambiguity(long offset,long length,int literalAscii) { }
    record Result(long bases,long ambiguousBases,List<Contig> contigs,List<Ambiguity> ambiguities) {
        Result {contigs=List.copyOf(contigs);ambiguities=List.copyOf(ambiguities);}
        Map<String,Object> report(){
            var sequences=contigs.stream().map(c->Map.of("name",c.name(),"sourceComment",c.sourceComment(),"offset",c.offset(),"length",c.length(),"ambiguityRuns",c.ambiguityRuns())).toList();
            var holes=ambiguities.stream().map(a->Map.of("offset",a.offset(),"length",a.length(),"literalAscii",a.literalAscii())).toList();
            return Map.of("bases",bases,"original_ambiguous_bases",ambiguousBases,"contigs",sequences,"ambiguity_runs",holes,"whole_original_forward_and_reverse_index_sequences_checked",true,"seeded_ambiguity_filler_is_biological_sequence",false);
        }
    }
    static Path component(Path prefix,String suffix){return prefix.resolveSibling(prefix.getFileName()+suffix);}
    static Result audit(Path fasta,Path prefix,Limits limits,Runnable cancellation)throws IOException {
        var scanner=new Scanner(limits,cancellation);
        try(var packed=new Packed(component(prefix,".pac"),limits.fileBytes());var numeric=new BwaMem2Io.Exact(component(prefix,".0123"),limits.fileBytes());var lines=new BwaMem2Io.Lines(fasta,limits.fileBytes(),limits.decodedBytes(),limits.lineBytes(),true,cancellation)){
            if(packed.bases<1||packed.bases>limits.bases()||numeric.original.original().size()!=Math.multiplyExact(packed.bases,2))throw new IOException("Entire original packed/numeric reference population differs or exceeds capacity");
            byte[] line;while((line=lines.next())!=null){
                if(line.length==0)continue;
                if(line[0]=='>')scanner.header(line);
                else {if(scanner.name==null||line[0]=='@'||line[0]=='+')throw new IOException("Malformed original FASTA; no record discarded or inferred");for(byte b:line){int code=scanner.base(b&255);if(packed.base(scanner.bases-1)!=code)throw new IOException("Original packed index differs from complete original FASTA/seeded ambiguity projection at base "+(scanner.bases-1));numeric.value(code);}}
            }
            scanner.finish();if(scanner.bases!=packed.bases)throw new IOException("Original FASTA and packed reference total bases differ");
            for(long position=scanner.bases;position>0;){if((position&65535)==0)cancellation.run();numeric.value(3-packed.base(--position));}
        }
        var result=new Result(scanner.bases,scanner.ambiguousBases,scanner.contigs,scanner.ambiguities);
        try(var ann=new BwaMem2Io.Exact(component(prefix,".ann"),limits.fileBytes());var amb=new BwaMem2Io.Exact(component(prefix,".amb"),limits.fileBytes())){
            ann.line(result.bases()+" "+result.contigs().size()+" 11");
            for(var contig:result.contigs()){cancellation.run();ann.line("0 "+contig.name()+" "+contig.sourceComment());ann.line(contig.offset()+" "+contig.length()+" "+contig.ambiguityRuns());}
            amb.line(result.bases()+" "+result.contigs().size()+" "+result.ambiguities().size());
            for(var ambiguity:result.ambiguities()){cancellation.run();amb.line(ambiguity.offset()+" "+ambiguity.length()+" "+(char)ambiguity.literalAscii());}
        }
        return result;
    }
    /** Random access uses a fixed 64KiB cache and validates every physical footer/padding byte. */
    static final class Packed implements AutoCloseable {
        final BwaMem2Io.State original;final RandomAccessFile file;final long bases;final byte[] cache=new byte[65536];long cacheStart=-1;int cached;
        Packed(Path path,long maximum)throws IOException {
            original=BwaMem2Io.state(path,maximum);file=new RandomAccessFile(path.toFile(),"r");
            try{long bytes=file.length();if(bytes<2)throw new IOException("Truncated original packed reference");file.seek(bytes-1);int remainder=file.readUnsignedByte();if(remainder>3)throw new IOException("Invalid original packed-reference remainder");bases=Math.addExact(Math.multiplyExact(bytes-2,4),remainder);file.seek(bytes-2);int tail=file.readUnsignedByte();int unused=remainder==0?255:(1<<((4-remainder)*2))-1;if((tail&unused)!=0)throw new IOException("Nonzero original packed-reference padding");}catch(IOException|RuntimeException failure){file.close();throw failure;}
        }
        int base(long position)throws IOException {
            if(position<0||position>=bases)throw new IOException("Original packed-reference coordinate outside entire reference");long index=position>>>2;
            if(index<cacheStart||index>=cacheStart+cached){cacheStart=index&~65535L;file.seek(cacheStart);cached=(int)Math.min(cache.length,original.original().size()-cacheStart);if(cached<1)throw new EOFException("Truncated original packed reference");file.readFully(cache,0,cached);}
            return((cache[(int)(index-cacheStart)]&255)>>>((3-(int)(position&3))*2))&3;
        }
        @Override public void close()throws IOException{try{file.close();}finally{original.verify();}}
    }
    private static final class Scanner {
        final Limits limits;final Runnable cancellation;final List<Contig> contigs=new ArrayList<>();final List<Ambiguity> ambiguities=new ArrayList<>();final Set<String> names=new HashSet<>();
        String name,comment;long bases,ambiguousBases,offset,length,random=(11L<<16)|0x330eL,runOffset=-1,runLength;int runCharacter,runs;
        Scanner(Limits limits,Runnable cancellation){this.limits=limits;this.cancellation=cancellation;}
        void header(byte[] line)throws IOException {
            flush();finishContig();if(contigs.size()>=limits.contigs())throw new IOException("Whole reference contig capacity exceeded; no omitted contig");
            int end=1;while(end<line.length&&!BwaMem2Nucleotides.space(line[end]&255)){if(line[end]==0)throw new IOException("Original NUL reference name is not representable");end++;}
            if(end==1)throw new IOException("Original reference has an empty contig name");name=NextflowFiles.utf8(Arrays.copyOfRange(line,1,end));if(!names.add(name))throw new IOException("Duplicate original reference name; no identifier renamed or discarded");
            comment=end==line.length?"(null)":NextflowFiles.utf8(Arrays.copyOfRange(line,end+1,line.length));if(comment.indexOf(0)>=0)throw new IOException("Original NUL reference comment is not representable");
            if(comment.isEmpty())comment="(null)";offset=bases;length=0;runs=0;
        }
        int base(int symbol)throws IOException {
            if(symbol<33||symbol>126)throw new IOException("Original FASTA sequence has non-ASCII/embedded whitespace bytes incompatible with the literal source index format; no base repaired");
            if(bases>=limits.bases()||length>=Integer.MAX_VALUE)throw new IOException("Whole original reference exceeds declared or original per-contig coordinate capacity");
            int code=BwaMem2Nucleotides.nt4(symbol);
            if(code>=4){
                if(runOffset<0||runCharacter!=symbol){flush();if(ambiguities.size()>=limits.ambiguityRuns())throw new IOException("Whole original ambiguity-run capacity exceeded; no run omitted");runOffset=bases;runLength=0;runCharacter=symbol;}runLength++;ambiguousBases++;
                random=(random*0x5deece66dL+0xbL)&((1L<<48)-1);code=(int)((random>>>17)&3);
            }else flush();
            bases++;length++;if((bases&65535)==0)cancellation.run();return code;
        }
        void flush(){if(runOffset>=0){ambiguities.add(new Ambiguity(runOffset,runLength,runCharacter));runs++;runOffset=-1;runLength=0;}}
        void finishContig()throws IOException {if(name!=null){if(length<1)throw new IOException("Empty original reference contig; no contig dropped");contigs.add(new Contig(name,comment,offset,length,runs));name=null;}}
        void finish()throws IOException{flush();finishContig();if(contigs.isEmpty()||bases<1)throw new IOException("No complete original reference sequence");}
    }
}
