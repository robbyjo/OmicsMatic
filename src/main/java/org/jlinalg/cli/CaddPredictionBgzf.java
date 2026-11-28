/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

/** Whole physical BGZF block population; decompression must additionally verify every block CRC. */
final class CaddPredictionBgzf {
    private CaddPredictionBgzf() { }
    private static final byte[] EOF=HexFormat.of().parseHex("1f8b08040000000000ff0600424302001b0003000000000000000000");
    record Statistics(long blocks,long bytes,long decodedBytes) { }
    static Statistics scan(Path source,long maximumDecoded,Runnable cancellation)throws IOException {
        try(var input=new RandomAccessFile(source.toFile(),"r")){
            long position=0,count=0,decoded=0;boolean terminal=false;
            while(position<input.length()){
                cancellation.run();input.seek(position);byte[] fixed=new byte[12];input.readFully(fixed);
                if(fixed[0]!=31||fixed[1]!=(byte)139||fixed[2]!=8||fixed[3]!=4)throw new IOException("Original CADD output requires complete BGZF blocks; ordinary gzip or trailing data is not substituted");
                int extraLength=(fixed[10]&255)|(fixed[11]&255)<<8;byte[] extra=new byte[extraLength];input.readFully(extra);int size=-1;
                for(int i=0;i<extra.length;){
                    if(i+4>extra.length)throw new IOException("Truncated original CADD BGZF extra field");int length=(extra[i+2]&255)|(extra[i+3]&255)<<8;
                    if(i+4+length>extra.length)throw new IOException("Original CADD BGZF extra length exceeds its complete header");
                    if(extra[i]=='B'&&extra[i+1]=='C'){if(length!=2||size>=0)throw new IOException("Duplicate/invalid original CADD BGZF BC subfield");size=((extra[i+4]&255)|(extra[i+5]&255)<<8)+1;}i+=4+length;
                }
                if(size<12+extraLength+8||size>65536||size>input.length()-position)throw new IOException("Invalid/truncated original CADD BGZF block size");
                input.seek(position+size-4);long expanded=Integer.toUnsignedLong(Integer.reverseBytes(input.readInt()));
                if(expanded>65536||expanded>maximumDecoded-decoded)throw new IOException("Complete original CADD BGZF decoded-byte capacity exceeded; no prefix admission");decoded+=expanded;
                if(expanded==0){byte[] block=new byte[size];input.seek(position);input.readFully(block);if(!Arrays.equals(block,EOF)||position+size!=input.length())throw new IOException("Original CADD output requires one final canonical BGZF EOF block and no hidden tail");terminal=true;}
                position+=size;count++;
            }
            if(!terminal)throw new IOException("Original CADD output is missing its complete final BGZF EOF block");return new Statistics(count,position,decoded);
        }
    }
}
