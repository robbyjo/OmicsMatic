/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;

/** Complete wrapped/unwrapped FASTQ inspection in original source mate order; never rewrites reads or names. */
final class BwaMem2Fastq {
    private BwaMem2Fastq() { }
    record Limits(long fileBytes,long decodedBytes,int lineBytes,int readBases,long reads,long bases) {
        Limits {if(fileBytes<1||decodedBytes<1||lineBytes<1||readBases<1||reads<1||bases<1)throw new IllegalArgumentException("Positive complete FASTQ capacities required");}
    }
    record Read(byte[] header,byte[] sequence,byte[] plus,byte[] quality,String sourceName,String projectedSequence,String qualityText,boolean trimmedName,long noncanonicalBases) { }
    static final class Reader implements AutoCloseable {
        final BwaMem2Io.Lines lines;final Limits limits;long records;
        Reader(Path file,Limits limits,Runnable cancellation)throws IOException {this.limits=limits;lines=new BwaMem2Io.Lines(file,limits.fileBytes(),limits.decodedBytes(),limits.lineBytes(),true,cancellation);}
        Read next()throws IOException {
            byte[] header;do{header=lines.next();}while(header!=null&&header.length==0);
            if(header==null)return null;
            if(header.length<2||header[0]!='@')throw new IOException("Malformed original FASTQ header at physical line "+lines.number+"; no record discarded");
            String name=BwaMem2Nucleotides.sourceName(header);byte[] sequence,plus,quality;
            var bases=new ByteArrayOutputStream();byte[] line;
            for(;;){line=lines.next();if(line==null)throw new IOException("Original FASTQ ended before its complete +/quality fields");if(line.length>0&&line[0]=='+'){plus=line;break;}if(line.length>0&&(line[0]=='@'||line[0]=='>'))throw new IOException("Original FASTQ has a new record before complete quality; no implicit FASTA or missing-quality conversion");if(line.length>limits.readBases()-bases.size())throw new IOException("Entire original read exceeds declared base capacity");bases.write(line);}
            sequence=bases.toByteArray();if(sequence.length==0)throw new IOException("Original empty FASTQ read is unassessable; no empty read discarded");
            var scores=new ByteArrayOutputStream();
            while(scores.size()<sequence.length){line=lines.next();if(line==null||line.length>sequence.length-scores.size())throw new IOException("Original FASTQ quality count differs; no suffix or record dropped");for(byte b:line)if((b&255)<33||(b&255)>126)throw new IOException("Original FASTQ requires literal Phred+33 ASCII quality bytes");scores.write(line);}
            quality=scores.toByteArray();int end=1;while(end<header.length&&!BwaMem2Nucleotides.space(header[end]&255))end++;
            String originalName=NextflowFiles.utf8(Arrays.copyOfRange(header,1,end));long unknown=0;for(byte b:sequence)if(BwaMem2Nucleotides.nt4(b&255)>=4)unknown++;
            records++;return new Read(header,sequence,plus,quality,name,BwaMem2Nucleotides.samSequence(sequence),new String(quality,StandardCharsets.US_ASCII),!name.equals(originalName),unknown);
        }
        @Override public void close()throws IOException{lines.close();}
    }
    static final class Inputs implements AutoCloseable {
        final Reader first,second;final Limits limits;Read pending;long reads,bases,fragments,nameProjections,noncanonicalBases;
        Inputs(Path one,Path two,Limits limits,Runnable cancellation)throws IOException {
            this.limits=limits;first=new Reader(one,limits,cancellation);Reader mate=null;try{if(two!=null)mate=new Reader(two,limits,cancellation);}catch(IOException|RuntimeException failure){first.close();throw failure;}second=mate;
        }
        Read next()throws IOException {
            Read read;
            if(pending!=null){read=pending;pending=null;}
            else {
                read=first.next();Read mate=second==null?null:second.next();
                if(read==null){if(mate!=null)throw new IOException("Original second FASTQ has extra mates; no tail discarded");return null;}
                if(second!=null&&(mate==null||!read.sourceName().equals(mate.sourceName())))throw new IOException("Original mate counts/names/order differ after the original /digit projection; no pairing repaired");
                pending=mate;fragments++;
            }
            if(reads>=limits.reads()||read.sequence().length>limits.bases()-bases)throw new IOException("Whole original FASTQ read/base population exceeds capacity; no prefix admitted");
            if(second!=null&&first.lines.decoded>limits.decodedBytes()-second.lines.decoded)throw new IOException("All decoded original mate streams together exceed capacity");
            reads++;bases+=read.sequence().length;noncanonicalBases+=read.noncanonicalBases();if(read.trimmedName())nameProjections++;return read;
        }
        Map<String,Object> report(){return Map.of("original_reads",reads,"original_bases",bases,"original_fragments",fragments,"original_source_name_suffix_projections",nameProjections,"original_noncanonical_nt4_bases",noncanonicalBases,"original_mate_files",second==null?1:2,"raw_original_input_bytes_rewritten",false);}
        @Override public void close()throws IOException{try{first.close();}finally{if(second!=null)second.close();}}
    }
    static Map<String,Object> inspect(Path one,Path two,Limits limits,Runnable cancellation)throws IOException {try(var inputs=new Inputs(one,two,limits,cancellation)){while(inputs.next()!=null){}if(inputs.reads==0)throw new IOException("No complete original FASTQ read; no biological result admitted");return inputs.report();}}
}
