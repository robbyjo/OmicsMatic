/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DragenDragmapTest {
    @TempDir Path temp;
    private Path data(String name,String contents) throws IOException {
        return Files.writeString(temp.resolve(name),contents);
    }

    @Test void matchesPairedTemplatesAndRejectsTruncationOrWrongMate() throws Exception {
        var a=data("left","@id/1 instrument\nAC\n+\n!!\n");
        var b=data("right","@id/2 paired\nTG\n+\n!!\n");
        assertEquals(1,DragenDragmap.countReads(a,b));
        data("right","@other/2\nAC\n+\n!!\n");
        assertThrows(IOException.class,()->DragenDragmap.countReads(a,b));
        data("right","@id/2\nAG\n+\n");
        assertThrows(IOException.class,()->DragenDragmap.countReads(a,b));
    }

    @Test void checksPrimaryMateCountsAndSeparateSupplementaryRecords() throws Exception {
        var header="@SQ\tSN:20\tLN:2000000\n@PG\tID: DRAGEN-OS\tVN:1.3.0\n";
        var r1="q\t99\t20\t100\t60\t2M\t=\t101\t3\tAC\t!!\n";
        var r2="q\t147\t20\t101\t60\t2M\t=\t100\t-3\tTG\t!!\n";
        var secondary="q\t355\t20\t202\t10\t2M\t=\t101\t0\tAC\t!!\n";
        var file=data("aligned.sam",header+r1+r2+secondary);
        assertArrayEquals(new long[]{2,2,1},DragenDragmap.summarizeSam(file,1,true));
        assertThrows(IOException.class,()->DragenDragmap.summarizeSam(file,2,true));
        data("aligned.sam",header+r1+r1);
        assertThrows(IOException.class,()->DragenDragmap.summarizeSam(file,1,true));
    }

    @Test void missingMapperSkipsWithAnAction() throws Exception {
        try(var sink=new PrintStream(OutputStream.nullOutputStream())) {
            int exit=DragenDragmap.run("dragmap-index",new String[]{"--fasta",temp.resolve("ref.fa").toString(),
                    "--out",temp.resolve("result").toString(),"--executable",temp.resolve("absent").toString()},sink,sink);
            assertEquals(3,exit);
            assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("--executable"));
            assertFalse(Files.exists(temp.resolve("result/index")));
        }
    }
}
