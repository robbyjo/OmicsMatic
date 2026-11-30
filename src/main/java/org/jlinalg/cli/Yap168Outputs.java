/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Entire source-report populations and complete concatenated-gzip validation. */
final class Yap168Outputs {
    private Yap168Outputs() { }
    record Trim(long input,long output,String status) { boolean warning(){return status.equals("WARN");} }
    record Rows(long rows,long methylated,long coverage,String decodedSha256) { }
    static Trim trim(Path path,long maximum)throws IOException {
        List<String> lines=utf8(bytes(path,5000000)).lines().toList();Trim found=null;
        for(int i=0;i+1<lines.size();i++) {
            String[] fields=lines.get(i).split("\t",-1);if(fields.length<2||!fields[0].equals("status")||!fields[1].equals("in_reads"))continue;
            String[] values=lines.get(++i).split("\t",-1);if(fields.length!=values.length||!Set.of("OK","WARN").contains(values[0])||found!=null)throw new IOException("Invalid or multiple complete Cutadapt minimal reports");
            int out=Arrays.asList(fields).indexOf("out_reads");if(out<0)throw new IOException("Cutadapt2.10 report lacks out_reads");long input=number(values[1]),output=number(values[out]);
            if(input>maximum||output>input)throw new IOException("Whole Cutadapt population exceeds declared read capacity");found=new Trim(input,output,values[0]);
        }
        if(found==null)throw new IOException("Missing complete original Cutadapt2.10 minimal report");return found;
    }
    private static long number(String value)throws IOException {
        if(!value.matches("0|[1-9][0-9]*"))throw new IOException("Require complete nonnegative source integer");
        try{return Long.parseLong(value);}catch(NumberFormatException bad){throw new IOException("Source count exceeds int64 capacity",bad);}
    }
    @FunctionalInterface private interface RowCheck { long[] inspect(String[] row)throws IOException; }
    static Rows allc(Path path,Map<String,Long> reference,Yap168Request.Limits limits,Runnable check)throws IOException {
        return rows(path,limits.allcRows(),limits.fileBytes(),limits.characters(),check,row->{
            if(row.length!=7||!reference.containsKey(row[0])||!Set.of("+","-").contains(row[2])||row[3].isEmpty())throw new IOException("Invalid complete original ALLC row");
            long position=number(row[1]),mc=number(row[4]),coverage=number(row[5]);number(row[6]);
            if(position<1||position>reference.get(row[0])||mc>coverage)throw new IOException("Original ALLC coordinate/count is invalid");return new long[]{mc,coverage};
        });
    }
    static Rows contacts(Path path,Map<String,Long> reference,long gap,Yap168Request.Limits limits,Runnable check)throws IOException {
        return rows(path,limits.contacts(),limits.fileBytes(),limits.characters(),check,row->{
            if(row.length!=8||!Set.of("0","1").contains(row[0])||!Set.of("0","1").contains(row[4])||!row[3].equals("0")||!row[7].equals("1")||!reference.containsKey(row[1])||!reference.containsKey(row[5]))throw new IOException("Invalid whole original contact row");
            long first=number(row[2]),second=number(row[6]);if(first<1||second<1||row[1].equals(row[5])&&Math.abs(Math.subtractExact(first,second))<=gap)throw new IOException("Original contact violates declared strict source min_gap");return new long[]{0,0};
        });
    }
    private static Rows rows(Path path,long maximum,long bytes,int characters,Runnable check,RowCheck inspect)throws IOException {
        MessageDigest digest;try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}
        long rows=0,mc=0,coverage=0;
        // Read every member and CRC/trailer, including after the last record.
        try(var input=GzipCompressorInputStream.builder().setPath(path).setDecompressConcatenated(true).get();var bounded=new FilterInputStream(input){
            private long count;
            private void consumed(int n)throws IOException{if(n>0){count=Math.addExact(count,n);if(count>bytes)throw new IOException("Whole decoded source report exceeds declared byte capacity");}}
            @Override public int read()throws IOException{int n=in.read();if(n>=0)consumed(1);return n;}
            @Override public int read(byte[] data,int offset,int length)throws IOException{int n=in.read(data,offset,length);consumed(n);return n;}
        };var reader=new BufferedReader(new InputStreamReader(bounded,StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT)))) {
            var line=new StringBuilder();for(int ch;(ch=reader.read())>=0;) {
                if(line.length()%4096==0)check.run();
                if(ch!='\n'){if(line.length()==characters)throw new IOException("Whole source report line exceeds declared capacity");line.append((char)ch);continue;}
                if(rows==maximum)throw new IOException("Whole source report population exceeds declared row capacity");
                String text=line.toString();long[] counts=inspect.inspect(text.split("\t",-1));mc=Math.addExact(mc,counts[0]);coverage=Math.addExact(coverage,counts[1]);digest.update((text+"\n").getBytes(StandardCharsets.UTF_8));rows++;line.setLength(0);
            }
            if(!line.isEmpty())throw new IOException("Original generated report lacks final newline; no partial row admitted");
        }
        return new Rows(rows,mc,coverage,HexFormat.of().formatHex(digest.digest()));
    }
    static Map<String,Object> summary(Rows rows){return Map.of("rows",rows.rows,"methylated",rows.methylated,"coverage",rows.coverage,"decoded_records_sha256",rows.decodedSha256);}
}
