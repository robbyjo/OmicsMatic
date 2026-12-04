/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DreamletCliTest {
    @TempDir Path dir;

    @Test void unavailableRuntimeReportsHowToRecover() throws Exception {
        Path input = Files.writeString(dir.resolve("cells.rds"),"unused"), out = dir.resolve("out");
        int code = DreamletCli.run(new String[]{"--method","aggregate","--version","1.4.1",
                "--input",input.toString(),"--rscript",dir.resolve("absent-R").toString(),
                "--out",out.toString()},System.out,System.err);
        assertEquals(3,code);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(out.resolve("results")));
    }

    @Test void nativeMetaPoolsStudiesAndPreservesSingletons() throws Exception {
        Path input = Files.writeString(dir.resolve("meta.tsv"),"study\tID\tassay\tlogFC\tt\nA\tg\tT\t0.2\t2\nB\tg\tT\t-0.1\t-0.3333333333333333\nA\th\tB\t0.5\t1\n");
        Path out = dir.resolve("meta");
        assertEquals(0,DreamletCli.run(new String[]{"--method","meta","--input",input.toString(),"--out",out.toString()},System.out,System.err));
        var rows = Files.readAllLines(out.resolve("results/meta.tsv"));
        assertEquals(3,rows.size());
        assertEquals(.17,Double.parseDouble(rows.get(1).split("\\t")[2]),1e-12);
        assertEquals("1",rows.get(2).split("\\t")[6]);
    }

    @Test void aggregateRejectsIgnoredModelOptions() {
        Path out = dir.resolve("out");
        int code = DreamletCli.run(new String[]{"--method","aggregate","--version","1.4.1",
                "--input","unused","--min-cells","5","--out",out.toString()},System.out,System.err);
        assertEquals(2,code);
        assertFalse(Files.exists(out));
    }
}
