/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ArchrCliTest {
    @TempDir Path dir;
    static final String HEADER="cell\tSample\tnFrags\tTSSEnrichment\tDoubletEnrichment\tDoubletScore\n";
    @Test void reproductiveThresholdsAndMissingScores() throws Exception {
        Path input=dir.resolve("input");
        Files.writeString(input,HEADER+"a\tA\t1778\t10\t1\t0\nb\tA\t1779\t8\tNA\t0\n"+
                "c\tA\t3499\t10\t0\t-1\nd\tA\t3500\t9.999\t1\tNA\ne\tA\t3500\t10\t-1\t-1\n");
        var notebook=ArchrFilter.run(input,ArchrFilter.Profile.NOTEBOOK,dir);
        assertEquals(List.of("b","c","d","e"),notebook.retained());
        assertEquals(2,notebook.missingMetrics());
        assertEquals(1,notebook.negativeEnrichment());
        assertEquals(List.of("e"),ArchrFilter.run(input,ArchrFilter.Profile.PAPER,dir).retained());
    }
    @Test void quotasUsePostQcSampleSizeAndStableTies() throws Exception {
        Path input=dir.resolve("input");
        var text=new StringBuilder(HEADER);
        for (int i=0; i<317; i++) {
            for (String sample : List.of("A","B")) {
                long fragments=sample.equals("B") && i==316 ? 4999 : 5000;
                text.append(sample+i+"\t"+sample+"\t"+fragments+"\t6\t"+(i==0 ? "100\tNA" : "1\t-Inf")+"\n");
            }
        }
        Files.writeString(input,text);
        var result=ArchrFilter.run(input,ArchrFilter.Profile.INTESTINAL,dir);
        assertEquals(630,result.retained().size());
        assertTrue(result.retained().containsAll(List.of("A0","B0","B2","A3")));
        assertFalse(result.retained().contains("A1"));
        assertFalse(result.retained().contains("A2"));
        assertFalse(result.retained().contains("B1"));
        assertFalse(result.retained().contains("B316"));
        assertEquals(List.of("Sample\tqc_pass\teligible\tdoublets_removed\tretained","A\t317\t316\t2\t315","B\t316\t315\t1\t315"),
                Files.readAllLines(dir.resolve("samples.tsv")));
    }
    @Test void invalidTableAndMissingRuntimePublishDiagnostics() throws Exception {
        Path input=dir.resolve("input");
        Files.writeString(input,HEADER+"a\tA\t1\t1\t1\t1\na\tA\t2\t2\t2\t2\n");
        Path failed=dir.resolve("failed"), skipped=dir.resolve("skipped");
        assertEquals(2,ArchrCli.run(new String[]{"--method","filter","--profile","intestinal","--cells",
                input.toString(),"--out",failed.toString()},System.out,System.err));
        assertEquals(3,ArchrCli.run(new String[]{"--method","fragments","--profile","intestinal","--fragments",
                input.toString(),"--sample","A","--rscript",dir.resolve("absent").toString(),"--out",skipped.toString()},System.out,System.err));
        for (Path path : List.of(failed,skipped)) {
            assertTrue(Files.isRegularFile(path.resolve("WARNINGS.md")));
            assertFalse(Files.exists(path.resolve("results")));
        }
    }
}
