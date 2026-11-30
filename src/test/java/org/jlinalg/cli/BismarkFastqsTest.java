/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BismarkFastqsTest {
    @TempDir Path temp;
    Path file(String name,String text,boolean compressed)throws Exception {
        Path path=temp.resolve(name);if(compressed)try(var out=new GZIPOutputStream(Files.newOutputStream(path))){out.write(text.getBytes(StandardCharsets.UTF_8));}else Files.writeString(path,text);return path;
    }
    @Test void wholeInputIsInspectedWithoutRenamingHeadersOrRepairingSequences()throws Exception {
        String text="@read comment\r\nAC.N\r\n+original header\r\nIIII\r\n@second\r\nTT\r\n+\r\nII";Path first=file("r1",text,true),second=file("r2","@declared-mate-A\nGG\n+\nII\n@declared-mate-B\nTT\n+\nII\n",false);byte[] bytes=Files.readAllBytes(first);
        var stats=BismarkFastqs.inspect(first,second,2,10000,1000,()->{});assertEquals(2,stats.reads());assertEquals(6,stats.firstBases());assertEquals(4,stats.secondBases());assertArrayEquals(bytes,Files.readAllBytes(first));
    }
    @Test void missingFinalRecordsCountMismatchesAndCorruptGzipNeverReturnPartialStats()throws Exception {
        Path good=file("good","@a\nAC\n+\nII\n",false),extra=file("extra","@a\nAC\n+\nII\n@b\nAC\n+\nII\n",false),shorter=file("short","@a\nAC\n+\n",false);
        assertThrows(IOException.class,()->BismarkFastqs.inspect(good,extra,10,10000,1000,()->{}));assertThrows(IOException.class,()->BismarkFastqs.inspect(shorter,null,10,10000,1000,()->{}));
        Path corrupt=file("corrupt","@a\nAC\n+\nII\n",true);byte[] raw=Files.readAllBytes(corrupt);raw[raw.length-8]^=1;Files.write(corrupt,raw);assertThrows(IOException.class,()->BismarkFastqs.inspect(corrupt,null,10,10000,1000,()->{}));
    }
    @Test void wholeReadDecodedByteAndRecordCapacitiesAreEnforced()throws Exception {
        Path source=file("plain","@header\nACGT\n+\nIIII\n",false);
        assertThrows(IOException.class,()->BismarkFastqs.inspect(source,null,0,1000,100,()->{}));assertThrows(IOException.class,()->BismarkFastqs.inspect(source,null,10,10,100,()->{}));assertThrows(IOException.class,()->BismarkFastqs.inspect(source,null,10,1000,3,()->{}));
        Path empty=file("empty","",false);assertEquals(0,BismarkFastqs.inspect(empty,null,0,100,100,()->{}).reads());
    }
    @Test void invalidQualityAndEncodingAreNotRepaired()throws Exception {
        Path bad=file("bad","@a\nAC\n+\nI \n",false);assertThrows(IOException.class,()->BismarkFastqs.inspect(bad,null,10,1000,100,()->{}));
        Path utf=temp.resolve("utf");Files.write(utf,new byte[]{(byte)0xc3,(byte)0x28});assertThrows(IOException.class,()->BismarkFastqs.inspect(utf,null,10,1000,100,()->{}));
    }
}
