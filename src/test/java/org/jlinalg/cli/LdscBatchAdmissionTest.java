/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscBatchAdmissionTest {
    @TempDir Path dir;

    private int run(String... extra) throws IOException {
        var args = new ArrayList<>(List.of("rg-batch","--traits",dir.resolve("traits.tsv").toString(),
                "--reference",dir.resolve("ref.tsv").toString(),"--m","1000","--n-blocks","2",
                "--model","fixed","--pairs","all","--out",dir.resolve("result").toString()));
        args.addAll(List.of(extra));
        try (var messages = new PrintStream(OutputStream.nullOutputStream())) {
            return LdscToolsCli.run(args.toArray(String[]::new),messages,messages);
        }
    }

    private void write(boolean extra) throws IOException {
        Files.writeString(dir.resolve("traits.tsv"), "trait\tfile\na\tx\nb\ty\n"+(extra ? "c\tw\n" : ""));
        StringBuilder ref = new StringBuilder("CHR\tSNP\tBP\tL2\tW_L2\n");
        var x = new StringBuilder("SNP\tA1\tA2\tZ\tN\n");
        var y = new StringBuilder(x);
        var w = new StringBuilder(x);
        for (int i=0; i<8; i++) {
            String id="rs"+i;
            ref.append("1\t"+id+"\t"+(i+1)+"\t1\t1\n");
            x.append(id+"\tA\tC\t2\t10000\n");
            y.append(id+"\tA\tC\t"+(i%4==3 ? "2" : extra && i==6 ? "-1.5" : "-2")+"\t10000\n");
            w.append(id+"\tA\tC\t1e250\t10000\n");
        }
        Files.writeString(dir.resolve("ref.tsv"),ref);
        Files.writeString(dir.resolve("x"),x);
        Files.writeString(dir.resolve("y"),y);
        Files.writeString(dir.resolve("w"),w);
    }

    @Test void repeatedBlocksRetainSourceInfinityButDoNotAdmitInference() throws IOException {
        write(false);
        assertEquals(2,run("--out-of-range-policy","retain-raw"));
        assertEquals(1,Files.readAllLines(dir.resolve("result/correlations.tsv")).size());
        var rows=Files.readAllLines(dir.resolve("result/diagnostics.tsv"));
        assertTrue(rows.get(1).startsWith("a\tb\t1\tFAIL2\t"));
        assertTrue(rows.get(1).endsWith("\tInfinity\t0.0\t-Infinity"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("zero jackknife SE"));
    }

    @Test void numericOverflowRemovesOnlyTheAffectedAudits() throws IOException {
        write(true);
        assertEquals(2,run("--chisq-max","10","--audit-variants","yes"));
        assertTrue(Files.exists(dir.resolve("result/variants-1.tsv.gz")));
        assertFalse(Files.exists(dir.resolve("result/variants-2.tsv.gz")));
        assertFalse(Files.exists(dir.resolve("result/variants-3.tsv.gz")));
        assertEquals(2,Files.readAllLines(dir.resolve("result/correlations.tsv")).size(), Files.readString(dir.resolve("result/WARNINGS.md")));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("Nonfinite LDSC chi-square product"));
    }
}
