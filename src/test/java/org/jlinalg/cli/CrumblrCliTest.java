/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CrumblrCliTest {
    @TempDir Path dir;

    @Test void historicalUncappedAndCurrentCappedWeightsDiffer() throws Exception {
        Path counts=dir.resolve("counts.tsv");
        Files.writeString(counts,"sample\tB\tT\ns1\t0\t0\ns2\t100\t100\n");
        for (String version : new String[]{"0.99.6","1.4.5"}) {
            Path out=dir.resolve(version);
            assertEquals(0,CrumblrCli.run(new String[]{"--method","transform","--version",version,
                    "--counts",counts.toString(),"--out",out.toString()},System.out,System.err));
            String[] weights=Files.readAllLines(out.resolve("results/weights.tsv")).get(1).split("\t");
            assertEquals(version.equals("0.99.6") ? 201 : 5,Double.parseDouble(weights[2]),1e-12);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no observed nuclei"));
        }
    }

    @Test void missingRuntimeDoesNotPublishPartialTransform() throws Exception {
        Path counts=dir.resolve("counts.tsv"),samples=dir.resolve("samples.tsv"),out=dir.resolve("absent");
        Files.writeString(counts,"sample\tB\tT\ns1\t0\t2\ns2\t1\t5\n");
        Files.writeString(samples,"sample\tage\ns1\t3\ns2\t4\n");
        assertEquals(3,CrumblrCli.run(new String[]{"--method","model","--version","0.99.6","--counts",counts.toString(),
                "--samples",samples.toString(),"--formula","~ age","--coefficient","age","--rscript",dir.resolve("absent-R").toString(),
                "--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("results")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIPPED"));
    }
}
