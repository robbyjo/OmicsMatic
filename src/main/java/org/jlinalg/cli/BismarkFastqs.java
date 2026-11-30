/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.*;
import java.nio.file.*;
import java.util.zip.GZIPInputStream;

/** Complete unwrapped original FASTQ inspection without sequence/header rewriting. */
final class BismarkFastqs {
    private BismarkFastqs() { }
    record Stats(long reads,long firstBases,long secondBases) { }
    static boolean gzip(Path path)throws IOException {try(var input=Files.newInputStream(path)){return input.read()==31&&input.read()==139;}}
    static Stats inspect(Path first,Path second,long maximumReads,long decodedBytes,int characters,Runnable check)throws IOException {
        if(second!=null&&Files.isSameFile(first,second))throw new IOException("The two declared mates must be separate original files");
        try(var a=new Reader(first,decodedBytes,characters);var b=second==null?null:new Reader(second,decodedBytes,characters)) {
            long reads=0,firstBases=0,secondBases=0;
            for(long length;(length=a.next())>=0;) {
                check.run();if(reads==maximumReads)throw new IOException("Whole FASTQ lane exceeds explicit read capacity; no prefix admitted");reads=Math.addExact(reads,1);firstBases=Math.addExact(firstBases,length);
                if(b!=null){long mate=b.next();if(mate<0)throw new IOException("Original paired FASTQ counts differ");secondBases=Math.addExact(secondBases,mate);}
            }
            if(b!=null&&b.next()>=0)throw new IOException("Original mate FASTQ contains extra records");return new Stats(reads,firstBases,secondBases);
        }catch(ArithmeticException overflow){throw new IOException("Complete FASTQ count capacity exceeded",overflow);}
    }
    private static final class Reader implements AutoCloseable {
        final java.io.Reader input;final long maximum;final int characters;final char[] buffer=new char[65536];int offset,available;long decoded;boolean eof;
        Reader(Path path,long maximum,int characters)throws IOException {
            this.maximum=maximum;this.characters=characters;InputStream raw=new BufferedInputStream(Files.newInputStream(path));
            try{input=new InputStreamReader(gzip(path)?new GZIPInputStream(raw):raw,StandardCharsets.UTF_8.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT));}catch(IOException|RuntimeException failure){raw.close();throw failure;}
        }
        String line()throws IOException {
            if(eof)return null;var text=new StringBuilder();boolean newline=false;
            while(true) {
                if(offset==available){available=input.read(buffer);offset=0;if(available<0){eof=true;available=0;break;}}
                char c=buffer[offset++];if(c=='\n'){newline=true;break;}if(text.length()==characters)throw new IOException("Original FASTQ line exceeds explicit record capacity");text.append(c);
            }
            if(!newline&&text.isEmpty())return null;String result=text.toString();decoded=Math.addExact(decoded,result.getBytes(StandardCharsets.UTF_8).length+(newline?1:0));if(decoded>maximum)throw new IOException("Whole decoded FASTQ file exceeds explicit complete-file capacity");return result.endsWith("\r")?result.substring(0,result.length()-1):result;
        }
        long next()throws IOException {
            String header=line();if(header==null)return -1;String sequence=line(),plus=line(),quality=line();
            if(!header.startsWith("@")||header.length()<2||sequence==null||plus==null||quality==null||!plus.startsWith("+")||sequence.length()!=quality.length())throw new IOException("Require complete original unwrapped four-line FASTQ records");
            for(int i=0;i<sequence.length();i++)if(sequence.charAt(i)<33||sequence.charAt(i)>126||quality.charAt(i)<33||quality.charAt(i)>126)throw new IOException("Original sequence/Phred33 quality contains control or non-ASCII bytes");
            return sequence.length();
        }
        public void close()throws IOException{input.close();}
    }
}
