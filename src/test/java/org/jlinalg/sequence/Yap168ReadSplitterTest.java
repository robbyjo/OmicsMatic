/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.sequence.Yap168ReadSplitter.*;
import static org.junit.jupiter.api.Assertions.*;

class Yap168ReadSplitterTest {
    @TempDir Path temp;
    private static final Limits LIMITS=new Limits(1000,1000000,3000,3000000,100000);
    private Path input(String text)throws IOException{return Files.writeString(temp.resolve("original.fq"),text,StandardCharsets.US_ASCII);}
    private static String record(String name,String sequence){return "@"+name+"\n"+sequence+"\n+\n"+"I".repeat(sequence.length())+"\n";}
    private Summary run(String text,Parameters p)throws IOException{return split(input(text),temp.resolve("split.fq"),false,p,LIMITS,()->{});}
    @Test void sourceShortThresholdIsStrictAndOverlappingEndsAreRetained()throws Exception {
        var summary=run(record("equal","ACGT")+record("overlap","ACGTA"),new Parameters(0,4,4,3));
        assertEquals(2,summary.inputReads());assertEquals(1,summary.skippedShortReads());assertEquals(2,summary.emittedRecords());
        assertEquals(record("overlap-l","ACGT")+record("overlap-r","CGTA"),Files.readString(temp.resolve("split.fq")));
    }
    @Test void middleUsesEntireInteriorAndIncludesExactMinimumBoundary()throws Exception {
        run(record("exact","ABCDEFGHIJK")+record("longer","ABCDEFGHIJKLMNO"),new Parameters(0,4,4,3));
        assertEquals(record("exact-l","ABCD")+record("exact-r","HIJK")+record("exact-m","EFG")+record("longer-l","ABCD")+record("longer-r","LMNO")+record("longer-m","EFGHIJK"),Files.readString(temp.resolve("split.fq")));
    }
    @Test void positiveBothEndTrimIsAppliedBeforeSourceShortCheck()throws Exception {
        var summary=run(record("trim","ABCDEFGHIJK"),new Parameters(2,3,3,1));
        assertEquals(7,summary.afterTrimBases());assertEquals(record("trim-l","CDE")+record("trim-r","GHI")+record("trim-m","F"),Files.readString(temp.resolve("split.fq")));
    }
    @Test void zeroRightSizeMeansWholeRightReadAndEmptyMiddleEndpoint()throws Exception {
        var summary=run(record("zero","ABCDE"),new Parameters(0,0,0,0));
        assertEquals(3,summary.emittedRecords());assertEquals(2,summary.emptyFragments());
        assertEquals(record("zero-l","")+record("zero-r","ABCDE")+record("zero-m",""),Files.readString(temp.resolve("split.fq")));
    }
    @Test void negativeTrimIsNoTrimAndNegativeSliceSizesStayLiteral()throws Exception {
        run(record("negative","ABCDEFG"),new Parameters(-1,-2,-3,-4));
        assertEquals(record("negative-l","ABCDE")+record("negative-r","DEFG")+record("negative-m",""),Files.readString(temp.resolve("split.fq")));
    }
    @Test void signedLongEdgesDoNotOverflowPythonStyleSlicing()throws Exception {
        var summary=run(record("wide","ABCD"),new Parameters(Long.MIN_VALUE,Long.MIN_VALUE,Long.MIN_VALUE,Long.MAX_VALUE));
        assertEquals(3,summary.emittedRecords());assertEquals(2,summary.emptyFragments());
        assertEquals(record("wide-l","")+record("wide-r","")+record("wide-m","ABCD"),Files.readString(temp.resolve("split.fq")));
    }
    @Test void suffixFollowsWholeHeaderAndInputIsNotRewritten()throws Exception {
        String original="@read comment \t\r\nACGTA\r\n+\r\nIIIII\r\n";Path source=input(original);
        var summary=split(source,temp.resolve("split.fq"),false,new Parameters(0,2,2,1),LIMITS,()->{});
        assertEquals(1,summary.headersWithBlanks());assertEquals(original,Files.readString(source));
        assertEquals(record("read comment \t-l","AC")+record("read comment \t-r","TA")+record("read comment \t-m","G"),Files.readString(temp.resolve("split.fq")));
    }
    @Test void gzipAndPlainOutputsHaveTheSameCompleteRecords()throws Exception {
        Path source=temp.resolve("input.gz");String original=record("gzip","ABCDEFGHI");try(var out=new GZIPOutputStream(Files.newOutputStream(source))){out.write(original.getBytes(StandardCharsets.US_ASCII));}
        var a=split(source,temp.resolve("split.fq"),false,new Parameters(0,3,3,3),LIMITS,()->{});
        var b=split(source,temp.resolve("split.fq.gz"),true,new Parameters(0,3,3,3),LIMITS,()->{});assertEquals(a,b);
        try(var in=new GZIPInputStream(Files.newInputStream(temp.resolve("split.fq.gz")))){assertEquals(Files.readString(temp.resolve("split.fq")),new String(in.readAllBytes(),StandardCharsets.US_ASCII));}
    }
    @Test void corruptGzipAndIncompleteLastReadNeverReturnACompleteSummary()throws Exception {
        Path corrupt=temp.resolve("bad.gz");try(var out=new GZIPOutputStream(Files.newOutputStream(corrupt))){out.write(record("one","ABCDE").getBytes(StandardCharsets.US_ASCII));}
        byte[] bytes=Files.readAllBytes(corrupt);bytes[bytes.length-8]^=1;Files.write(corrupt,bytes);
        assertThrows(IOException.class,()->split(corrupt,temp.resolve("bad-output"),false,new Parameters(0,2,2,1),LIMITS,()->{}));
        assertThrows(IOException.class,()->split(input(record("valid","ABCDE")+"@incomplete\nAAAA\n+\n"),temp.resolve("last-output"),false,new Parameters(0,2,2,1),LIMITS,()->{}));
    }
    @Test void exactCapacitiesIncludeAllRowsAndRefuseAnOutputPrefix()throws Exception {
        Path source=input(record("one","ABCDE"));var p=new Parameters(0,2,2,1);
        assertThrows(IOException.class,()->split(source,temp.resolve("records"),false,p,new Limits(1,1000,2,1000,100),()->{}));
        assertThrows(IOException.class,()->split(source,temp.resolve("bytes"),false,p,new Limits(1,1000,3,1,100),()->{}));
        assertThrows(IOException.class,()->split(source,temp.resolve("input"),false,p,new Limits(0,1000,3,1000,100),()->{}));
        assertThrows(IOException.class,()->split(source,temp.resolve("chars"),false,p,new Limits(1,1000,3,1000,2),()->{}));
    }
    @Test void existingOutputAndCancellationPreserveOriginals()throws Exception {
        Path source=input(record("one","ABCDE")),output=Files.writeString(temp.resolve("keep"),"existing");
        assertThrows(FileAlreadyExistsException.class,()->split(source,output,false,new Parameters(0,2,2,1),LIMITS,()->{}));assertEquals("existing",Files.readString(output));
        assertThrows(java.util.concurrent.CancellationException.class,()->split(source,temp.resolve("cancel"),false,new Parameters(0,2,2,1),LIMITS,()->{throw new java.util.concurrent.CancellationException("controlled");}));
    }
    @Test void mismatchedRepeatedDescriptionsFailEvenWhenTheReadWouldBeSkipped()throws Exception {
        Path source=input("@first\nACGT\n+different\nIIII\n");
        assertThrows(IOException.class,()->split(source,temp.resolve("bad-plus"),false,new Parameters(0,40,40,30),LIMITS,()->{}));
        Path valid=temp.resolve("matching.fq");Files.writeString(valid,"@name with comment\nACGT\n+name with comment\nIIII\n");
        assertEquals(3,split(valid,temp.resolve("matching-output"),false,new Parameters(0,1,1,1),LIMITS,()->{}).emittedRecords());
    }
    @Test void trailingGarbageIsNotAdmittedAfterAValidGzipMember()throws Exception {
        Path source=temp.resolve("trailing.gz");try(var out=new GZIPOutputStream(Files.newOutputStream(source))){out.write(record("whole","ACGTACGT").getBytes(StandardCharsets.US_ASCII));}
        Files.write(source,"deliberate-invalid-trailing-data".getBytes(StandardCharsets.US_ASCII),StandardOpenOption.APPEND);
        assertThrows(IOException.class,()->split(source,temp.resolve("trailing-output"),false,new Parameters(0,2,2,1),LIMITS,()->{}));
    }
}
