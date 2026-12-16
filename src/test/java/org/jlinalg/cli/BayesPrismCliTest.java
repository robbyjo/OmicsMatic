/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BayesPrismCliTest {
    @TempDir Path tmp;
    private static final String CELL = "cell_id\tcell_type\tcell_state";
    private static final String BULK = "sample_id";

    private String table(String head,String... rows) {
        StringBuilder s = new StringBuilder(head);
        for (int i=0;i<100;i++) s.append("\tg").append(i);
        s.append('\n');
        for (String row : rows) s.append(row).append("\t1".repeat(100)).append('\n');
        return s.toString();
    }

    private String run(int expected,String ref,String mix) throws Exception {
        Path out = tmp.resolve("out");
        String[] args = {"deconvolve","--reference",Files.writeString(tmp.resolve("cells"),ref).toString(),
                "--mixture",Files.writeString(tmp.resolve("bulk"),mix).toString(),
                "--rscript",tmp.resolve("no-Rscript").toString(),"--out",out.toString()};
        var log = new ByteArrayOutputStream();
        int rc = BayesPrismCli.run(args,System.out,new PrintStream(log));
        assertEquals(expected,rc,log.toString());
        assertTrue(log.toString().contains(expected==3?"SKIP3":"FAIL2"));
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        assertFalse(Files.exists(out.resolve("fractions.tsv")));
        return log.toString();
    }

    @Test void strictOnePercentThresholdAndMissingRuntime() throws Exception {
        String ref = table(CELL,"r1\tA\ta","r2\tA\tb","r3\tB\tc");
        assertTrue(run(3,ref,table(BULK,"s")).contains("executable"));
    }
    @Test void oneStateCannotRepresentTwoTypes() throws Exception {
        assertTrue(run(2,table(CELL,"r1\tA\ta","r2\tB\ta"),table(BULK,"s")).contains("Multiple cell types"));
    }
    @Test void rejectFractionalCounts() throws Exception {
        assertTrue(run(2,table(CELL,"r1\tA\ta","r2\tB\tb"),
                table(BULK,"s").replaceFirst("\t1\n","\t0.5\n")).contains("nonnegative integer"));
    }
    @Test void insufficientOverlapAfterBulkFiltering() throws Exception {
        assertTrue(run(2,table(CELL,"r1\tA\ta","r2\tB\tb"),
                "sample_id\tg0\tg1\ns1\t2\t1\n").contains("outlier screen"));
    }
    @Test void duplicateGene() throws Exception {
        assertTrue(run(2,table(CELL,"r1\tA\ta","r2\tB\tb"),
                table(BULK,"s").replace("\tg1\t","\tg0\t")).contains("Duplicate header"));
    }
    @Test void validateOutputIdentityAndSimplex() throws Exception {
        Path file = tmp.resolve("fractions");
        String header = "sample_id\tA\tB\n";
        for (String row : List.of("s\t.3\t.5","s\t0\tNaN","s\t-1\t2","x\t.1\t.9")) {
            Files.writeString(file,header+row+"\n");
            assertThrows(IOException.class,() -> BayesPrismCli.validateFractions(file,Set.of("s"),Set.of("A","B")));
        }
        Files.writeString(file,header+"s\t.5\t.5\n");
        BayesPrismCli.validateFractions(file,Set.of("s"),Set.of("A","B"));
    }
}
