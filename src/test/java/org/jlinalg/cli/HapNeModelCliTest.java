/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;

class HapNeModelCliTest {
    @TempDir Path dir;
    void fixture() throws Exception {
        Files.writeString(dir.resolve("regions"),"NAME\tLENGTH\nb\t60\na\t100\n");
        Files.writeString(dir.resolve("a.ibd.hist"),"0.02\t0.03\t10\n0.03\t0.04\t0\n0.04\t0.05\t0\n");
        Files.writeString(dir.resolve("b.ibd.hist"),"0.02\t0.03\t2\n0.03\t0.04\t1\n0.04\t0.05\t0\n");
        Files.writeString(dir.resolve("history"),"generation\tne_haploid\n0\t20000\n10\t8000\n40\t12000\n");
    }
    int run(String op,String dest,String... extra) {
        var o=new ArrayList<>(List.of(op,"--sample-size","99","--histograms",dir.toString(),"--regions",dir.resolve("regions").toString(),"--out",dir.resolve(dest).toString()));
        if(!op.equals("fit-constant"))o.addAll(List.of("--history",dir.resolve("history").toString()));
        o.addAll(List.of(extra));return HapNeModelCli.run(o.toArray(String[]::new),System.out,System.err);
    }
    @Test void sourceTailTrimmingAndAgeWarning() throws Exception {
        fixture(); assertEquals(0,run("predict","model","--age-samples",dir.resolve("history").toString()));
        assertEquals(5,Files.readAllLines(dir.resolve("model/predictions.tsv")).size());
        assertTrue(Files.readString(dir.resolve("model/WARNINGS.txt")).contains("contemporaneous"));
        assertEquals(2,run("predict","model"));
    }
    @Test void missingBinsAndNegativeCountsHaveDifferentActionableReceipts() throws Exception {
        fixture();Files.delete(dir.resolve("a.ibd.hist"));
        assertEquals(3,run("predict","missing"));
        Files.writeString(dir.resolve("a.ibd.hist"),"0.02\t0.03\t-1\n");
        assertEquals(2,run("fit-constant","bad"));assertFalse(Files.exists(dir.resolve("bad/predictions.tsv")));
    }
    @Test void fixedKnotAndConstantFitsReturnPredictedHistograms() throws Exception {
        fixture();assertEquals(0,run("fit-constant","constant"));
        assertEquals(0,run("fit-history","regularized","--sigma2","0.001"));
        assertEquals(4,Files.readAllLines(dir.resolve("regularized/history.tsv")).size());
    }
}
