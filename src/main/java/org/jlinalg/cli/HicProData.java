/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.SAMRecord;
import org.jlinalg.omics.contact.HicProDnaseClassifier;
import org.jlinalg.omics.contact.HicProRestrictionClassifier;
import static org.jlinalg.omics.contact.HicProRestrictionClassifier.*;

/** Literal complete reference/FASTQ inspection and source-specific joining/row rendering. */
final class HicProData {
    private HicProData(){ }
    record Reference(Map<String,Long> sizes,long bases,long ambiguousBases){Reference{sizes=Collections.unmodifiableMap(new LinkedHashMap<>(sizes));}}
    record ReadInfo(String originalName,String sourceJoinKey,long bases){ }
    record Fastq(long pairs,long firstBases,long secondBases,long matePairsWithDifferentOriginalNames){ }
    record Classified(Kind kind,String row,String orientation,boolean equalCoordinatesAcrossChromosomes,boolean ambiguousFragment,boolean missingFragment){ }
    static boolean asciiSpace(char c){return c==' '||c=='\t'||c=='\r'||c=='\n'||c=='\f'||c=='\u000b';}
    static String firstWord(String text)throws IOException{int i=0;while(i<text.length()&&!asciiSpace(text.charAt(i)))i++;if(i==0)throw new IOException("Empty original sequence/read identifier");return text.substring(0,i);}
    /** Original mergeSAM.py get_read_name compares the prefix; original mate names are never assigned a new value. */
    static String sourceKey(String name){int slash=name.indexOf('/'),space=name.indexOf(' ');int stop=slash<0?space:space<0?slash:Math.min(slash,space);return stop<0?name:name.substring(0,stop);}
    static Reference reference(Path fasta,Path sizes,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException {
        var lengths=new LinkedHashMap<String,Long>();String name=null;long length=0,total=0,ambiguous=0;
        try(var lines=new HicProIo.Lines(fasta,capacity,true,cancellation)){
            String row;while((row=lines.next())!=null){
                if(row.startsWith(">")){
                    if(name!=null){if(length<1)throw new IOException("Empty original FASTA contig");lengths.put(name,length);total=Math.addExact(total,length);}
                    name=firstWord(row.substring(1));if(lengths.containsKey(name))throw new IOException("Repeated literal FASTA identifier; no merge or alias");if(lengths.size()>=capacity.bins())throw new IOException("Entire reference contig population exceeds native bin capacity");length=0;
                }else{
                    if(name==null){if(row.isBlank())continue;throw new IOException("Sequence precedes original FASTA header");}
                    for(int i=0;i<row.length();i++){char c=row.charAt(i);if(asciiSpace(c))continue;if(c>127)throw new IOException("Unqualified non-ASCII FASTA sequence symbol; no replacement");c=Character.toUpperCase(c);if("ACGTNURYSWKMBDHV".indexOf(c)<0)throw new IOException("Unqualified original FASTA symbol; no sequence replacement");if("ACGT".indexOf(c)<0)ambiguous++;length=Math.incrementExact(length);if(length>Integer.MAX_VALUE)throw new IOException("Complete source contig exceeds signed HiC-Pro coordinate profile");}
                }
            }
        }
        if(name==null||length<1)throw new IOException("Entire nonempty original FASTA required");lengths.put(name,length);total=Math.addExact(total,length);
        var declared=new LinkedHashMap<String,Long>();try(var lines=new HicProIo.Lines(sizes,capacity,false,cancellation)){
            String row;while((row=lines.next())!=null){if(row.isEmpty())continue;String[] f=row.strip().split("[ \\t]+",-1);if(f.length!=2||!f[1].matches("[1-9][0-9]*"))throw new IOException("Source chromosome sizes require exactly two literal fields");long n;try{n=Long.parseLong(f[1]);}catch(NumberFormatException error){throw new IOException("Original chromosome-size overflow",error);}if(n>Integer.MAX_VALUE||declared.put(f[0],n)!=null)throw new IOException("Repeated/oversized original chromosome size");}
        }
        if(!declared.equals(lengths))throw new IOException("Whole original FASTA and explicit chromosome-size identities/lengths differ; no alias, omitted contig or reference subset");return new Reference(declared,total,ambiguous);
    }
    static ReadInfo read(String header,HicProIo.Lines input)throws IOException {
        if(header==null||!header.startsWith("@"))throw new IOException("Expected complete original FASTQ header");String name=firstWord(header.substring(1));long bases=0;String row;
        while((row=input.next())!=null&&!row.startsWith("+")){
            for(int i=0;i<row.length();i++){char c=row.charAt(i);if(c>127)throw new IOException("Unqualified non-ASCII FASTQ sequence symbol; no replacement");c=Character.toUpperCase(c);if("ACGTNURYSWKMBDHV".indexOf(c)<0)throw new IOException("Unqualified original FASTQ sequence symbol; no repair or dropping");}bases=Math.addExact(bases,row.length());
        }
        if(row==null)throw new IOException("Original FASTQ sequence lacks its plus line");long qualities=0;boolean consumed=false;
        while(qualities<bases||!consumed){row=input.next();if(row==null)throw new IOException("Truncated complete original FASTQ quality");consumed=true;for(int i=0;i<row.length();i++)if(row.charAt(i)<33||row.charAt(i)>126)throw new IOException("Invalid original FASTQ quality byte");qualities=Math.addExact(qualities,row.length());if(qualities>bases)throw new IOException("Original FASTQ sequence/quality lengths differ");}
        return new ReadInfo(name,sourceKey(name),bases);
    }
    static Fastq fastqs(List<HicProRequest.Library> libraries,Path allNames,Path joinKeys,Path firstNames,Path secondNames,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException {
        long pairs=0,bases1=0,bases2=0,different=0;
        try(var names=Files.newBufferedWriter(allNames,java.nio.charset.StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);var keys=Files.newBufferedWriter(joinKeys,java.nio.charset.StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);var names1=Files.newBufferedWriter(firstNames,java.nio.charset.StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);var names2=Files.newBufferedWriter(secondNames,java.nio.charset.StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)){
            for(var library:libraries)try(var first=new HicProIo.Lines(library.first(),capacity,true,cancellation);var second=new HicProIo.Lines(library.second(),capacity,true,cancellation)){
                String header;while((header=first.next())!=null){if(++pairs>capacity.reads())throw new IOException("Entire original paired FASTQ population exceeds capacity");ReadInfo a=read(header,first),b=read(second.next(),second);if(!a.sourceJoinKey().equals(b.sourceJoinKey()))throw new IOException("Original HiC-Pro first-slash mate join keys/order differ; no identifier repair");names.write(a.originalName());names.write('\n');names.write(b.originalName());names.write('\n');names1.write(a.originalName());names1.write('\n');names2.write(b.originalName());names2.write('\n');keys.write(a.sourceJoinKey());keys.write('\n');if(!a.originalName().equals(b.originalName()))different++;bases1=Math.addExact(bases1,a.bases());bases2=Math.addExact(bases2,b.bases());}
                if(second.next()!=null)throw new IOException("Original second FASTQ has extra records");
            }
        }
        return new Fastq(pairs,bases1,bases2,different);
    }
    private static Read joined(Read read,String key){return new Read(key,read.chromosome(),read.referenceId(),read.start(),read.referenceLength(),read.reverse(),read.unmapped());}
    static Classified classify(SAMRecord first,SAMRecord second,HicProRestrictionClassifier.Index fragments,HicProRequest.Science science)throws IOException {
        if(!first.getFirstOfPairFlag()||first.getSecondOfPairFlag()||second.getFirstOfPairFlag()||!second.getSecondOfPairFlag())throw new IOException("Original mapped BAM does not contain adjacent source R1/R2 records");
        Read a=Read.fromSam(first),b=Read.fromSam(second);String key=sourceKey(a.name());if(!key.equals(sourceKey(b.name())))throw new IOException("Original HiC-Pro BAM first-slash mate join differs");
        Kind kind;Long insert=null;String orientation;boolean equal=false,ambiguous=false,missing=false;Lookup f1=new Lookup(null,0),f2=new Lookup(null,0);
        if(science.protocol()==HicProRequest.Protocol.RESTRICTION){var o=HicProRestrictionClassifier.classify(joined(a,key),joined(b,key),fragments,new Settings(science.minInsert(),science.maxInsert(),science.minFragment(),science.maxFragment(),science.minCis()));kind=o.kind();insert=o.insertSize();orientation=o.orientation();f1=o.first();f2=o.second();equal=o.sourceEqualFragmentCoordinatesAcrossChromosomes();ambiguous=f1.overlaps()>1||f2.overlaps()>1;missing=!a.unmapped()&&f1.overlaps()==0||!b.unmapped()&&f2.overlaps()==0;}
        else{var o=HicProDnaseClassifier.classify(joined(a,key),joined(b,key),science.minCis());kind=o.kind();orientation=o.orientation();}
        if(science.protocol()==HicProRequest.Protocol.RESTRICTION&&kind==Kind.SI&&missing)throw new IOException("Original restriction singleton lacks a fragment: upstream writer may reuse a previous singleton fragment or fail uninitialized. Retain original rows and logs; no repaired singleton row or complete result admitted");
        String row=null;
        if(!a.unmapped()&&!b.unmapped()){
            boolean ordered=a.referenceId()==b.referenceId()?a.fivePrime()<b.fivePrime():a.referenceId()<b.referenceId();Read left=ordered?a:b,right=ordered?b:a;Lookup lf=ordered?f1:f2,rf=ordered?f2:f1;SAMRecord l=ordered?first:second,r=ordered?second:first;boolean dnase=science.protocol()==HicProRequest.Protocol.DNASE;
            row=String.join("\t",left.name(),left.chromosome(),Long.toString(left.fivePrime()+1),strand(left),right.chromosome(),Long.toString(right.fivePrime()+1),strand(right),dnase?"NA":insert==null?"None":insert.toString(),dnase?"NA":fragment(lf),dnase?"NA":fragment(rf),Integer.toString(l.getMappingQuality()),Integer.toString(r.getMappingQuality()),"");
        }else if(!a.unmapped())row=String.join("\t",a.name(),a.chromosome(),Long.toString(a.fivePrime()+1),strand(a),"*","*","*","*",science.protocol()==HicProRequest.Protocol.DNASE?"*":fragment(f1),"*",Integer.toString(first.getMappingQuality()),"*");
        else if(!b.unmapped())row=String.join("\t",b.name(),"*","*","*",b.chromosome(),Long.toString(b.fivePrime()+1),strand(b),"*","*",science.protocol()==HicProRequest.Protocol.DNASE?"*":fragment(f2),"*",Integer.toString(second.getMappingQuality()));
        return new Classified(kind,row,orientation,equal,ambiguous,missing);
    }
    private static String strand(Read read){return read.reverse()?"-":"+";}
    private static String fragment(Lookup value){return value.fragment()==null?"None":value.fragment().name();}
}
