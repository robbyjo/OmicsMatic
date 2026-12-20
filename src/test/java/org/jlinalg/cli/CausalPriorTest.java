/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CausalPriorTest {
    @TempDir Path dir;
    Path ppi, output;
    @BeforeEach void setup() throws IOException {
        output = dir.resolve("out");
        ppi = Files.writeString(dir.resolve("ppi.csv"),",source,mor,target\n"
                + "0,X,1,RELA\n1,CXCR4,1,B\n2,B,-1,RELA\n3,B,-1,RELA\n4,RELA,1,STAT2\n"
                + "5,CXCR4,1,Z\n6,REL,1,H\n7,Z,1,Z\n");
    }

    private String check(int code, String profile, String... flags) throws IOException {
        var list = new ArrayList<>(List.of("prepare","--profile",profile,"--network",ppi.toString(),"--out",output.toString()));
        Collections.addAll(list,flags);
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        assertEquals(code,CausalFitCli.run(list.toArray(String[]::new),stream,stream),log::toString);
        assertTrue(read("analysis-status.json").contains("\"exit_code\":" + code));
        assertTrue(read("WARNINGS.md").contains(code==2 ? "FAIL2" : code==3 ? "SKIP3" : "No solver"));
        if (code != 0) try (var files = Files.list(output)) {
            assertEquals(3,files.count());
        }
        return log.toString();
    }

    private String read(String name) throws IOException { return Files.readString(output.resolve(name)); }

    @Test void r046KeepsFullOrderedPriorAndExplainsLosses() throws IOException {
        check(0,"r046");
        assertEquals("source\tmor\ttarget\nB\t-1\tRELA\nCXCR4\t1\tB\nCXCR4\t1\tZ\nREL\t1\tH\n"
                + "RELA\t1\tSTAT2\nX\t1\tRELA\nTFF2\t1\tCXCR4\nTFF3\t1\tCXCR4\n",read("network.tsv"));
        assertEquals("source\tmor\ttarget\nB\t-1\tRELA\nCXCR4\t1\tB\nRELA\t1\tSTAT2\nTFF3\t1\tCXCR4\n",
                read("retained.tsv"));
        assertEquals("node\tscore\nRELA\t6.7939353\nSTAT2\t4.6996174\n",read("outputs.tsv"));
        assertTrue(read("measurements.tsv").contains("output\tNFKB\t2.5713763\tabsent"));
        assertTrue(read("measurements.tsv").contains("output\tREL\t4.339127\tunreachable"));
        assertTrue(read("summary.tsv").contains("duplicates\t1\n"));
        assertTrue(read("summary.tsv").contains("self_links\t1\n"));
        assertTrue(read("WARNINGS.md").contains("Fit skipped"));
        assertFalse(Files.exists(output.resolve("weights.tsv")));
    }

    @Test void filterActivityOnCellTypeFdrAndCaseSensitiveSubstring() throws IOException {
        var act = Files.writeString(dir.resolve("acts.csv"),"tf,activity,fdr,cell_type\n"
                + "RELA,2,0.05,Monocyte\nB,4,0,Monocyte\nSTAT2,4,0.050001,Monocyte\n"
                + "STAT2,1,0,Other\nstat2,3,0,Monocyte\nRELA,-1,0,Monocyte\n");
        var w = Files.writeString(dir.resolve("w"),"node\tweight\nB\t0.1\n");
        check(0,"r046","--activities",act.toString(),"--weights",w.toString());
        assertEquals("node\tscore\nRELA\t-1.0\n",read("outputs.tsv"));
        assertTrue(read("summary.tsv").contains("selected_activities\t2\n"));
        assertTrue(read("nodes.tsv").contains("B\ttrue\ttrue\ttrue\t0.1\t0.1\n"));
        assertTrue(read("nodes.tsv").contains("CXCR4\ttrue\ttrue\ttrue\t\t10\n"));
        assertTrue(read("nodes.tsv").contains("TFF3\ttrue\ttrue\ttrue\t\t0\n"));
    }

    @Test void generalProfilePreservesOrderAndCycles() throws IOException {
        var in = Files.writeString(dir.resolve("inputs"),"node\tscore\nD\t1\nCXCR4\t2\nQ\t3\n");
        var out = Files.writeString(dir.resolve("outputs"),"node\tscore\nRELA\t-1\n");
        Files.writeString(ppi,"8,B,1,CXCR4\n9,D,1,Q\n",StandardOpenOption.APPEND);
        check(0,"network","--inputs",in.toString(),"--outputs",out.toString());
        assertTrue(read("network.tsv").startsWith("source\tmor\ttarget\nX\t1\tRELA\nCXCR4\t1\tB\n"));
        assertEquals("source\tmor\ttarget\nCXCR4\t1\tB\nB\t-1\tRELA\nB\t1\tCXCR4\n",read("retained.tsv"));
        assertEquals("node\tscore\nCXCR4\t2.0\n",read("inputs.tsv"));
    }

    @Test void noPath() throws IOException {
        Files.writeString(ppi,"source,mor,target\nRELA,1,CXCR4\n");
        assertTrue(check(2,"r046").contains("No directed"));
    }
    @Test void missingFile() throws IOException {
        Files.delete(ppi);
        check(3,"r046");
    }
    @Test void noFictitiousSign() throws IOException {
        Files.writeString(ppi,"8,B,1,RELA\n",StandardOpenOption.APPEND);
        assertTrue(check(2,"r046").contains("opposing signs"));
    }
    @Test void malformedSign() throws IOException {
        Files.writeString(ppi,"8,B,0,A\n",StandardOpenOption.APPEND);
        check(2,"r046");
    }
    @Test void incompatibleOptions() throws IOException { check(2,"r046","--inputs",ppi.toString()); }
    @Test void rejectDuplicateHeader() throws IOException {
        Files.writeString(ppi,"source,mor,target,mor\nCXCR4,1,REL,1\n");
        check(2,"r046");
    }
    @Test void invalidFdr() throws IOException {
        var acts = Files.writeString(dir.resolve("act"),"tf\tactivity\tfdr\tcell_type\nRELA\t1\t-0.1\tMonocyte\n");
        check(2,"r046","--activities",acts.toString());
    }
    @Test void noPartialOutputOnMissingMatrix() throws IOException {
        check(3,"r046","--expression",dir.resolve("unavailable").toString());
    }
}
