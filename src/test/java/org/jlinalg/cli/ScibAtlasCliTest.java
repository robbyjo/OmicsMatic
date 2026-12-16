/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScibAtlasCliTest {
    @TempDir Path tmp;
    private static final String METRICS = "metric\tvalue\nASW_label\t0.8\nASW_label/batch\t0.7\nPCR_batch\t0\n"
            + "isolated_label_silhouette\t0.8\ngraph_conn\t1\nhvg_overlap\t0.25\n";

    void validate(String s) throws IOException {
        ScibAtlasCli.validate(Files.writeString(tmp.resolve("m.tsv"),s));
    }
    @Test void completeMetrics() throws Exception { validate(METRICS); }
    @Test void rejectsOmissions() { assertThrows(IOException.class,() -> validate(METRICS.replace("PCR_batch\t0\n",""))); }
    @Test void rejectsDuplicates() { assertThrows(IOException.class,() -> validate(METRICS+"graph_conn\t1\n")); }
    @Test void rejectsNonfinite() { assertThrows(IOException.class,() -> validate(METRICS.replace("0.25","NaN"))); }
    @Test void rejectsOutOfRange() { assertThrows(IOException.class,() -> validate(METRICS.replace("0.25","1.2"))); }
    @Test void missingPython() throws Exception {
        Path out = tmp.resolve("new");
        Path f = Files.writeString(tmp.resolve("input"),"no runtime");
        var err = new ByteArrayOutputStream();
        String[] args = {"benchmark","--pre",f.toString(),"--post",f.toString(),"--python",
                tmp.resolve("absent").toString(),"--embedding","X","--out",out.toString()};
        assertEquals(3,ScibAtlasCli.run(args,System.out,new PrintStream(err)));
        assertTrue(err.toString().contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("metrics.tsv")));
    }
}
