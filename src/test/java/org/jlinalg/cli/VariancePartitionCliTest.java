/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VariancePartitionCliTest {
    @TempDir Path dir;

    @Test void reordersBySampleAndReportsUndefinedFractions() throws Exception {
        Path matrix=dir.resolve("features"), samples=dir.resolve("samples"), out=dir.resolve("result");
        Files.writeString(matrix,"feature\tx\ty\tz\tw\na\t1\t2\t3\tNA\nb\t2\t2\t2\t2\n");
        Files.writeString(samples,"sample\tage\nz\t3\nx\t1\nw\t4\ny\t2\n");
        int code=VariancePartitionCli.run(new String[]{"--method","single","--matrix",matrix.toString(),"--samples",samples.toString(),
                "--predictor","age","--out",out.toString()},System.out,System.err);
        assertEquals(0,code);
        assertEquals("a\t3\t1.0\t0.0",Files.readAllLines(out.resolve("results/fractions.tsv")).get(1));
        assertTrue(Files.readString(out.resolve("results/fractions.tsv")).contains("b\t4\tNA\tNA"));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void unavailableExternalRuntimeSkipsWithoutPublishingResults() throws Exception {
        Path data=dir.resolve("data"), output=dir.resolve("out");
        Files.writeString(data,"feature\tx\na\t1\n");
        int code=VariancePartitionCli.run(new String[]{"--method","fractions","--matrix",data.toString(),"--samples",data.toString(),
                "--formula","~ age","--r-library",dir.resolve("absent").toString(),"--out",output.toString()},System.out,System.err);
        assertEquals(3,code);assertFalse(Files.exists(output.resolve("results")));
    }
}
