/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.junit.jupiter.api.Assertions.*;

class CaddPredictionBgzfTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path directory;int serial;
    Path bgzf(byte[] payload)throws IOException {Path p=directory.resolve("source-"+(serial++)+".bgz");try(var out=new BlockCompressedOutputStream(p.toFile())){out.write(payload);}return p;}
    Path changed(byte[] bytes)throws IOException {return Files.write(directory.resolve("changed-"+(serial++)+".bgz"),bytes);}
    @Test void everyPhysicalBlockAndDecodedByteIsCounted()throws Exception {
        byte[] data=new byte[150000];new Random(17).nextBytes(data);Path p=bgzf(data);var result=CaddPredictionBgzf.scan(p,data.length,()->{});
        assertEquals(data.length,result.decodedBytes());assertEquals(Files.size(p),result.bytes());assertTrue(result.blocks()>2);
    }
    @Test void canonicalEmptyBgzfTerminatorIsAcceptedExplicitly()throws Exception {
        Path p=bgzf(new byte[0]);assertEquals(28,Files.size(p));var result=CaddPredictionBgzf.scan(p,1,()->{});assertEquals(1,result.blocks());assertEquals(0,result.decodedBytes());
    }
    @Test void completeDataWithoutCanonicalFinalTerminatorIsRefused()throws Exception {
        byte[] data=Files.readAllBytes(bgzf(new byte[]{1,2,3}));Path p=changed(Arrays.copyOf(data,data.length-28));assertThrows(IOException.class,()->CaddPredictionBgzf.scan(p,100,()->{}));
    }
    @Test void earlyTerminatorCannotHideAnotherCompleteBgzfStream()throws Exception {
        byte[] data=Files.readAllBytes(bgzf(new byte[]{1,2,3}));var bytes=new ByteArrayOutputStream();bytes.write(data);bytes.write(data);Path p=changed(bytes.toByteArray());assertThrows(IOException.class,()->CaddPredictionBgzf.scan(p,100,()->{}));
    }
    @Test void ordinaryGzipAndEveryTruncatedFixedHeaderAreRejected()throws Exception {
        var raw=new ByteArrayOutputStream();try(var gzip=new GZIPOutputStream(raw)){gzip.write(new byte[]{1,2});}Path p=changed(raw.toByteArray());assertThrows(IOException.class,()->CaddPredictionBgzf.scan(p,100,()->{}));
        byte[] valid=Files.readAllBytes(bgzf(new byte[]{1,2}));for(int n=0;n<12;n++){Path shortHeader=changed(Arrays.copyOf(valid,n));assertThrows(IOException.class,()->CaddPredictionBgzf.scan(shortHeader,100,()->{}));}
    }
    @Test void declaredWholeDecodedCapacityAndMalformedBlockSizeCannotAdmitPrefix()throws Exception {
        Path p=bgzf(new byte[]{1,2});assertThrows(IOException.class,()->CaddPredictionBgzf.scan(p,1,()->{}));byte[] data=Files.readAllBytes(p);data[16]=0;data[17]=0;Path malformed=changed(data);assertThrows(IOException.class,()->CaddPredictionBgzf.scan(malformed,100,()->{}));
    }
}
