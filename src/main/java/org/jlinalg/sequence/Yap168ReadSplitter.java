/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.*;
import java.math.BigInteger;
import java.nio.charset.*;
import java.nio.file.*;
import java.util.Objects;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;

/** cemba_data1.6.8 split_fastq_reads, with complete explicit FASTQ capacities.
 * Original method copyright2018-2020 Hanqing Liu, MIT; retain the packaged
 * /org/jlinalg/omics/yap168/NOTICE.txt and LICENSE-CEMBA-DATA.txt.
 * Source slices are Python slices, including zero and negative endpoints.
 * The middle parameter is a minimum, not an emitted fragment length.
 * Headers and sequences are not normalized; source suffixes follow the full name.
 */
public final class Yap168ReadSplitter {
    private Yap168ReadSplitter() { }
    public record Parameters(long trimBoth,long left,long right,long middleMinimum) { }
    public record Limits(long inputReads,long decodedInputBytes,long outputRecords,
            long decodedOutputBytes,int recordCharacters) {
        public Limits {
            if(inputReads<0||decodedInputBytes<0||outputRecords<0||decodedOutputBytes<0||recordCharacters<1)
                throw new IllegalArgumentException("Explicit complete read/byte/record capacities required");
        }
    }
    public record Summary(long inputReads,long inputBases,long afterTrimBases,long skippedShortReads,
            long emittedRecords,long emittedBases,long emptyFragments,long headersWithBlanks,
            long decodedInputBytes,long decodedOutputBytes) { }

    /** Creates a NEW output, retaining any partial file on failure. This method
     * does not admit a workflow result or install/run any external program.
     * gzipOutput is explicit; input gzip is detected from its original bytes.
     */
    public static Summary split(Path input,Path output,boolean gzipOutput,Parameters parameters,
            Limits limits,Runnable cancellation)throws IOException {
        Objects.requireNonNull(parameters);Objects.requireNonNull(limits);Objects.requireNonNull(cancellation);
        if(!Files.isRegularFile(input,LinkOption.NOFOLLOW_LINKS))throw new IOException("Complete original FASTQ must be a regular unlinked file");
        long inputReads=0,inputBases=0,trimmedBases=0,skipped=0,blanks=0;
        var threshold=BigInteger.valueOf(parameters.left).add(BigInteger.valueOf(parameters.right)).add(BigInteger.valueOf(parameters.middleMinimum));
        try(var reader=new Records(input,limits.decodedInputBytes,limits.recordCharacters);
                var writer=new Fragments(output,gzipOutput,limits)) {
            for(Record read;(read=reader.next(cancellation))!=null;) {
                cancellation.run();if(inputReads==limits.inputReads)throw new IOException("Complete original FASTQ exceeds declared read capacity; no prefix admitted");
                inputReads=Math.addExact(inputReads,1);inputBases=Math.addExact(inputBases,read.sequence.length());
                if(read.name.indexOf(' ')>=0||read.name.indexOf('\t')>=0)blanks=Math.addExact(blanks,1);
                if(parameters.trimBoth>0)read=slice(read,BigInteger.valueOf(parameters.trimBoth),BigInteger.valueOf(parameters.trimBoth).negate());
                int length=read.sequence.length();trimmedBases=Math.addExact(trimmedBases,length);
                if(length<=Math.max(parameters.left,parameters.right)){skipped=Math.addExact(skipped,1);continue;}
                writer.write(slice(read,BigInteger.ZERO,BigInteger.valueOf(parameters.left)),"-l",cancellation);
                writer.write(slice(read,BigInteger.valueOf(parameters.right).negate(),BigInteger.valueOf(length)),"-r",cancellation);
                if(BigInteger.valueOf(length).compareTo(threshold)>=0)
                    writer.write(slice(read,BigInteger.valueOf(parameters.left),BigInteger.valueOf(parameters.right).negate()),"-m",cancellation);
            }
            writer.finish();cancellation.run();return new Summary(inputReads,inputBases,trimmedBases,skipped,
                    writer.records,writer.bases,writer.empty,blanks,reader.bytes,writer.bytes);
        }catch(ArithmeticException overflow){throw new IOException("Complete source read/fragment count capacity exceeded; no prefix admitted",overflow);}
    }
    private record Record(String name,String sequence,String qualities) { }
    private static int endpoint(BigInteger value,int length) {
        BigInteger normalized=value.signum()<0?value.add(BigInteger.valueOf(length)):value;
        if(normalized.signum()<0)return 0;if(normalized.compareTo(BigInteger.valueOf(length))>0)return length;return normalized.intValueExact();
    }
    private static Record slice(Record read,BigInteger start,BigInteger stop) {
        int from=endpoint(start,read.sequence.length()),to=Math.max(from,endpoint(stop,read.sequence.length()));
        return new Record(read.name,read.sequence.substring(from,to),read.qualities.substring(from,to));
    }
    private static final class Records implements AutoCloseable {
        final Reader input;final long maximum;final int characters;long bytes;int offset,available;boolean eof;
        final char[] buffer=new char[65536];
        Records(Path file,long maximum,int characters)throws IOException {
            this.maximum=maximum;this.characters=characters;var raw=new BufferedInputStream(Files.newInputStream(file));raw.mark(2);int first=raw.read(),second=raw.read();raw.reset();
            try{input=new InputStreamReader(first==31&&second==139?GzipCompressorInputStream.builder().setInputStream(raw).setDecompressConcatenated(true).get():raw,
                    StandardCharsets.US_ASCII.newDecoder().onMalformedInput(CodingErrorAction.REPORT).onUnmappableCharacter(CodingErrorAction.REPORT));}
            catch(IOException|RuntimeException failure){raw.close();throw failure;}
        }
        String line(Runnable cancellation)throws IOException {
            if(eof)return null;var value=new StringBuilder();boolean newline=false;
            while(true) {
                if(offset==available){cancellation.run();available=input.read(buffer);offset=0;if(available<0){eof=true;available=0;break;}}
                char c=buffer[offset++];if(c=='\n'){newline=true;break;}
                if(value.length()==characters)throw new IOException("Original FASTQ line exceeds explicit record-character capacity");value.append(c);
            }
            if(!newline&&value.isEmpty())return null;
            bytes=Math.addExact(bytes,value.length()+(newline?1L:0L));if(bytes>maximum)throw new IOException("Whole decoded FASTQ exceeds explicit byte capacity");
            if(!value.isEmpty()&&value.charAt(value.length()-1)=='\r')value.setLength(value.length()-1);return value.toString();
        }
        Record next(Runnable cancellation)throws IOException {
            String name=line(cancellation);if(name==null)return null;
            String sequence=line(cancellation),plus=line(cancellation),quality=line(cancellation);
            if(!name.startsWith("@")||sequence==null||plus==null||!plus.startsWith("+")||quality==null||sequence.length()!=quality.length())
                throw new IOException("Require complete original unwrapped ASCII FASTQ records with equal sequence/quality lengths");
            if(plus.length()>1&&!plus.substring(1).equals(name.substring(1)))throw new IOException("Original FASTQ repeated sequence descriptions differ; the second description must be empty or equal to the complete first description");
            return new Record(name.substring(1),sequence,quality);
        }
        @Override public void close()throws IOException{input.close();}
    }
    private static final class Fragments implements AutoCloseable {
        final OutputStream output;final Limits limits;long records,bases,empty,bytes;boolean finished;
        Fragments(Path file,boolean gzip,Limits limits)throws IOException {
            this.limits=limits;var raw=new BufferedOutputStream(Files.newOutputStream(file,StandardOpenOption.CREATE_NEW));
            try{output=gzip?new GZIPOutputStream(raw):raw;}catch(IOException|RuntimeException failure){raw.close();throw failure;}
        }
        void write(Record read,String suffix,Runnable cancellation)throws IOException {
            cancellation.run();if(records==limits.outputRecords)throw new IOException("Complete source split output exceeds explicit record capacity; no prefix admitted");
            String text="@"+read.name+suffix+"\n"+read.sequence+"\n+\n"+read.qualities+"\n";
            byte[] row=text.getBytes(StandardCharsets.US_ASCII);if(row.length>limits.decodedOutputBytes-bytes)throw new IOException("Complete decoded source split output exceeds explicit byte capacity; no prefix admitted");
            output.write(row);bytes=Math.addExact(bytes,row.length);records=Math.addExact(records,1);bases=Math.addExact(bases,read.sequence.length());if(read.sequence.isEmpty())empty=Math.addExact(empty,1);
        }
        void finish()throws IOException {if(!finished){output.flush();if(output instanceof GZIPOutputStream gzip)gzip.finish();finished=true;}}
        @Override public void close()throws IOException {output.close();}
    }
}
