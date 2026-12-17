/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class ProteinGroupsCliTest {
    @TempDir Path dir;
    private static final String DESIGN = "sample\tgroup\na\tA\nb\tA\nc\tA\nd\tB\ne\tB\n";
    private static final String HEADER = "Protein IDs\ta\tb\tc\td\te\n";
    private static final String TMT = "Protein IDs\tReverse\tPotential contaminant\tOnly identified by site\tUnique peptides\ta\tb\tc\td\te\n";

    private Path run(String mode, String input, String design, int code) throws IOException {
        Path table=Files.writeString(dir.resolve("measurements.tsv"),input);
        Path map=dir.resolve("design.tsv");
        if (design!=null) Files.writeString(map,design);
        Path dest=dir.resolve("result");
        var log=new ByteArrayOutputStream();
        try (var console=new PrintStream(log,true,UTF_8)) {
            int actual=ProteinGroupsCli.run(new String[]{mode,"--input",table.toString(),
                    "--design",map.toString(),"--out",dest.toString()},console,console);
            assertEquals(code,actual,log.toString(UTF_8));
        }
        if (code!=0) {
            assertTrue(log.toString(UTF_8).contains(code==3?"SKIP3":"FAIL2"));
            for (String f : List.of("matrix","excluded","imputed","quantiles"))
                assertFalse(Files.exists(dest.resolve(f+".tsv")));
        }
        return dest;
    }

    @Test void ibaqRequiresEveryGroupAndImputesAfterFiltering() throws IOException {
        Path out = run("ibaq",HEADER+"P1\t1\t2\t4\t8\t4\nP2\t4\t2\t4\t8\t4\n"+
                "P3\t0\t2\t4\t8\t4\nP4\t0.5\t2\t4\tNA\t4\nP5\t1\t0\t\t8\t4\n",DESIGN,0);
        var matrix = Files.readAllLines(out.resolve("matrix.tsv"));
        assertEquals(4,matrix.size());
        assertEquals(0.02,Double.parseDouble(matrix.get(3).split("\t")[1]),1e-13);
        assertEquals(2,Files.readAllLines(out.resolve("imputed.tsv")).size());
        assertEquals(3,Files.readAllLines(out.resolve("excluded.tsv")).size());
    }

    @Test void whollyMissingSampleKeepsNAAndWarns() throws IOException {
        Path out = run("ibaq",HEADER+"P1\t0\t2\t4\t8\t4\n",DESIGN,0);
        assertTrue(Files.readString(out.resolve("matrix.tsv")).contains("P1\tNA\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No observed values for a"));
    }

    @Test void reporterModeRejectsFlagsAndRequiresOneCompleteGroup() throws IOException {
        Path out=run("tmt",TMT+"P1\t\t\t\t1\t0\tNA\t2\t4\t8\nP2\t\t\t\t2\t1\t2\t3\t0\t0\n"+
                "P3\t+\t\t\t2\t1\t2\t3\t4\t8\nP4\t\t+\t\t2\t1\t2\t3\t4\t8\n"+
                "P5\t\t\t+\t2\t1\t2\t3\t4\t8\nP6\t\t\t\t0\t1\t2\t3\t4\t8\n"+
                "P7\t\t\t\t1\t0\t2\t3\t4\t0\n",DESIGN,0);
        assertEquals(List.of("protein_id\ta\tb\tc\td\te","P1\tNA\tNA\t2.0\t4.0\t8.0",
                "P2\t1.0\t2.0\t3.0\tNA\tNA"),Files.readAllLines(out.resolve("matrix.tsv")));
        assertEquals(6,Files.readAllLines(out.resolve("excluded.tsv")).size());
        assertFalse(Files.exists(out.resolve("imputed.tsv")));
    }

    @Test void duplicateSampleFails() throws IOException {
        run("ibaq",HEADER+"P1\t1\t2\t3\t4\t5\n",DESIGN+"a\tB\n",2);
    }

    @Test void missingMappingSkips() throws IOException {
        run("ibaq",HEADER+"P1\t1\t2\t3\t4\t5\n",null,3);
    }

    @Test void malformedFlagFails() throws IOException {
        run("tmt",TMT+"P1\tfalse\t\t\t1\t1\t2\t3\t4\t5\n",DESIGN,2);
    }

    @Test void negativeIntensityFailsWithoutPartialOutput() throws IOException {
        run("ibaq",HEADER+"P1\t1\t2\t3\t4\t5\nP2\t-1\t2\t3\t4\t5\n",DESIGN,2);
    }

    @Test void duplicateProteinFails() throws IOException {
        run("ibaq",HEADER+"P1\t1\t2\t3\t4\t5\nP1\t1\t2\t3\t4\t5\n",DESIGN,2);
    }
}
