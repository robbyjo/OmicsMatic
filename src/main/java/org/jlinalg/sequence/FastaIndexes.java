/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.reference.FastaSequenceIndex;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.charset.CodingErrorAction;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;

/** Native Java FASTA byte-offset indexes, including actual LF/CRLF line widths. */
public final class FastaIndexes {
    private FastaIndexes() { }
    public static FastaSequenceIndex build(Path reference) throws IOException {
        if (!Files.isRegularFile(reference)) throw new IOException("Reference FASTA does not exist: " + reference);
        try (var stream = Files.newInputStream(reference)) {
            int first = stream.read(), second = stream.read();
            if (first == 0x1f && second == 0x8b) throw new IOException("Native index validation requires uncompressed FASTA; compressed FASTA needs a separate .gzi-aware workflow");
        }
        return buildWithBlankSeparators(reference);
    }
    private static FastaSequenceIndex buildWithBlankSeparators(Path reference)throws IOException {
        // HTSJDK5's creator indexes an empty byte array for a trailing blank
        // line in the original complete Bowtie2 lambda reference. Count exact
        // original byte offsets here instead of rewriting/filtering that input.
        // A short sequence line or blank separator ends a contig's sequence;
        // bases cannot resume before another header. CRLF widths are literal.
        var rows=new StringBuilder();var names=new HashSet<String>();String name=null;
        long length=0,location=0;int lineBases=0,lineBytes=0;boolean ended=false;
        try(var input=new Lines(reference)) {
            for(Line line;(line=input.next())!=null;) {
                if(line.header!=null) {
                    if(name!=null)append(rows,name,length,location,lineBases,lineBytes);
                    name=line.header;if(!names.add(name))throw new IOException("Duplicate FASTA reference sequence: "+name);
                    length=0;location=input.position;lineBases=0;lineBytes=0;ended=false;
                }else if(line.bases==0) {
                    if(name!=null)ended=true;
                }else {
                    if(name==null||ended)throw new IOException("FASTA sequence resumes after a blank/short line or lacks a header");
                    if(lineBases==0){lineBases=line.bases;lineBytes=line.width;}
                    else if(line.width>lineBytes||line.bases>lineBases)throw new IOException("Inconsistent FASTA sequence line width in "+name);
                    else if(line.width<lineBytes||line.bases<lineBases)ended=true;
                    length=Math.addExact(length,line.bases);
                }
            }
            if(name!=null)append(rows,name,length,location,lineBases,lineBytes);
            if(names.isEmpty())throw new IOException("Reference FASTA has no indexed sequences");
            return new FastaSequenceIndex(new ByteArrayInputStream(rows.toString().getBytes(StandardCharsets.UTF_8)));
        }catch(ArithmeticException failure){throw new IOException("FASTA index exceeds coordinate/line capacity",failure);}
    }
    private static void append(StringBuilder rows,String name,long bases,long location,int lineBases,int lineBytes)throws IOException {
        if(bases==0)throw new IOException("Reference sequence is empty: "+name);
        rows.append(name).append('\t').append(bases).append('\t').append(location).append('\t').append(lineBases).append('\t').append(lineBytes).append('\n');
    }
    private record Line(String header,int bases,int width) { }
    private static final class Lines implements AutoCloseable {
        final InputStream input;final byte[] buffer=new byte[65536];int cursor,available;long position;
        Lines(Path path)throws IOException{input=Files.newInputStream(path);}
        int nextByte()throws IOException {
            if(cursor==available){available=input.read(buffer);cursor=0;if(available<0){available=0;return -1;}}
            position=Math.addExact(position,1);return buffer[cursor++]&255;
        }
        Line next()throws IOException {
            int value=nextByte();if(value<0)return null;boolean header=value=='>';int width=0,bases=0;boolean cr=false;
            var token=header?new ByteArrayOutputStream():null;boolean nameEnded=false;
            while(value>=0&&value!='\n') {
                width=Math.addExact(width,1);
                if(cr)throw new IOException("FASTA carriage return is not followed by newline");
                if(value=='\r')cr=true;
                else if(header) {
                    if(width>1&&!nameEnded) {
                        if(value==' '||value=='\t'){if(token.size()>0)nameEnded=true;}
                        else {if(value<33)throw new IOException("Control character in FASTA header");if(token.size()==1048576)throw new IOException("FASTA name exceeds index capacity");token.write(value);}
                    }
                }else {
                    // Preserve previous literal byte indexing of spaces/tabs;
                    // indexing does not repair or certify biological sequences.
                    if((value<33&&value!=' '&&value!='\t')||value>126)throw new IOException("Unsupported sequence byte in uncompressed FASTA");
                    bases=Math.addExact(bases,1);
                }
                value=nextByte();
            }
            if(cr&&value!='\n')throw new IOException("FASTA carriage return is not followed by newline");
            // Preserve the previous indexer's actual width for an unterminated
            // single-line sequence; do not invent a newline or alter the input.
            if(value=='\n')width=Math.addExact(width,1);
            if(header) {
                if(token.size()==0)throw new IOException("Empty FASTA sequence name");
                String name=StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT).decode(ByteBuffer.wrap(token.toByteArray())).toString();
                return new Line(name,0,width);
            }
            return new Line(null,bases,width);
        }
        public void close()throws IOException{input.close();}
    }
    public static void validate(Path reference, Path fai) throws IOException {
        verified(reference, fai);
    }
    /** Check the supplied index and return the same index snapshot for subsequent queries. */
    public static FastaSequenceIndex verified(Path reference, Path fai) throws IOException {
        FastaSequenceIndex actual = build(reference), supplied;
        try { supplied = new FastaSequenceIndex(fai); }
        catch (RuntimeException failure) { throw new IOException("Invalid FASTA index: " + fai + ": " + failure.getMessage(), failure); }
        if (!actual.equals(supplied)) throw new IOException("FASTA index does not match the actual sequence lengths, byte offsets or LF/CRLF line widths. Regenerate .fai from this exact FASTA using hts-tools --method fasta-index, preserve the old index, and place the verified new index beside the reference.");
        return actual;
    }
}
