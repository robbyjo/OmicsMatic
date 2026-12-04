/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StrobealignCliTest {
    @TempDir Path dir;

    @Test void historicalSearchLimitsAndRescue() {
        var flags = new ArrayList<String>();
        StrobealignCli.configure(flags,"locityper-target","0.13.0",86);
        assertEquals("344",value(flags,"-N")); assertEquals("344",value(flags,"-M")); assertEquals("4",value(flags,"-R"));
        flags.clear();
        StrobealignCli.configure(flags,"locityper-target","0.11.0",198);
        assertEquals("5940",value(flags,"-M")); assertFalse(flags.contains("-R"));
        flags.clear();
        StrobealignCli.configure(flags,"locityper-target","0.11.0",2000);
        assertEquals("30000",value(flags,"-N"));
        flags.clear();
        StrobealignCli.configure(flags,"locityper-target","0.13.0",1000000);
        assertEquals("25000",value(flags,"-N")); assertEquals("25000",value(flags,"-R"));
        flags.clear();
        StrobealignCli.configure(flags,"locityper-background","0.11.0",1);
        assertTrue(flags.contains("-U")); assertEquals("0",value(flags,"-R"));
    }

    private static String value(List<String> args,String flag) { return args.get(args.indexOf(flag)+1); }

    @Test void uncompressedRecruitedReadsWithGzipSuffix() throws Exception {
        Path reads = dir.resolve("recruited.fq.gz");
        Files.writeString(reads,"@one/1\nA\n+\nI\n@one/2\nC\n+\nI\n");
        assertEquals(2,StrobealignData.checkReads(reads,null,true,null));
    }

    @Test void mateMismatchAndMissingRuntime() throws Exception {
        Path r1=dir.resolve("one.fq"), r2=dir.resolve("two.fq");
        Files.writeString(r1,"@x/1\nAA\n+\n!!\n"); Files.writeString(r2,"@y/2\nTT\n+\n!!\n");
        assertThrows(java.io.IOException.class,() -> StrobealignData.checkReads(r1,r2,false,null));
        Path out = dir.resolve("skipped");
        int status = StrobealignCli.run(new String[]{"--edition","0.13.0","--executable",dir.resolve("absent").toString(),
                "--reference",r1.toString(),"--reads1",r1.toString(),"--out",out.toString()},System.out,System.err);
        assertEquals(3,status); assertFalse(Files.exists(out.resolve("results")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--executable"));
    }
}
