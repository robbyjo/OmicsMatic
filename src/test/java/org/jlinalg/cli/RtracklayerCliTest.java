/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RtracklayerCliTest {
    @TempDir Path dir;

    @Test void pausingUsesInclusiveWidthsAndOnePseudocountInEachRegion() throws Exception {
        Files.writeString(dir.resolve("counts.tsv"),"id\ttss_width\tbody_width\ttss_count\tbody_count\na\t401\t4001\t0\t0\nb\t401\t4001\t4\t1\n");
        RtracklayerCli.writePausing(dir);
        var rows=Files.readAllLines(dir.resolve("pausing.tsv"));
        assertEquals(4001.0/401,Double.parseDouble(rows.get(1).split("\t")[5]),1e-12);
        assertEquals(5.0*4001/(401*2),Double.parseDouble(rows.get(2).split("\t")[5]),1e-12);
    }

    @Test void missingRuntimeSkipsWithActionAndNoResults() throws Exception {
        Path track=Files.writeString(dir.resolve("track"),"unused"), out=dir.resolve("run");
        int code=RtracklayerCli.run(new String[]{"--method","import","--bigwig",track.toString(),"--rscript",
                dir.resolve("absent").toString(),"--out",out.toString()},System.out,System.err);
        assertEquals(3,code);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Rscript"));
        assertFalse(Files.exists(out.resolve("results")));
    }

    @Test void missingInputFailsBeforeLaunch() throws Exception {
        Path out=dir.resolve("failure");
        int code=RtracklayerCli.run(new String[]{"--method","liftover","--chain",dir.resolve("missing.chain").toString(),
                "--regions",dir.resolve("ranges.tsv").toString(),"--out",out.toString()},System.out,System.err);
        assertEquals(2,code);
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        assertFalse(Files.exists(out.resolve("results")));
    }
}
