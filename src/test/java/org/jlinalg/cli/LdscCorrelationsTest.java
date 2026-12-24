/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class LdscCorrelationsTest {
    @TempDir Path temp;
    private static final String S = "id\tA\tB\tC\nA\t1\t.4\t.1\nB\t.4\t1\t.2\nC\t.1\t.2\t1\n";
    private static final String HEADER = "ID\tLEFT\tRIGHT\n";

    private Path run(int expected, String contrast, String data, String first, double variance) throws IOException {
        var dir = Files.createTempDirectory(temp, "run");
        var output = dir.resolve("out");
        var args = new ArrayList<>(List.of("correlations", "--covariance", dir.resolve("S").toString(),
                "--sampling", dir.resolve("V").toString(), "--out", output.toString()));
        if (data != null) Files.writeString(dir.resolve("S"),data);
        String[] labels = {first,"A:B","A:C","B:B","B:C","C:C"};
        var text = new StringBuilder("id\t" + String.join("\t",labels) + "\n");
        for (String a : labels) {
            text.append(a);
            for (String b : labels) text.append('\t').append(a.equals(b) ? variance : 0);
            text.append('\n');
        }
        Files.writeString(dir.resolve("V"),text);
        if (contrast != null) {
            args.add("--contrasts");
            args.add(Files.writeString(dir.resolve("list"),contrast).toString());
        }
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected,LdscToolsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains(expected==3 ? "SKIP3" : "FAIL2"),log::toString);
            for (String file : List.of("R.tsv","V_rg.tsv","correlations.tsv","differences.tsv"))
                assertFalse(Files.exists(output.resolve(file)));
        }
        return output;
    }

    @Test void directMatrixOutputsAndPairedInference() throws IOException {
        Path p = run(0,HEADER+"AB-AC\tA:B\tA:C\n",S,"A:A",.04);
        var r = GeneticConditionalCli.read(p.resolve("R.tsv"),null,new HashMap<>());
        assertEquals(List.of("A","B","C"),r.labels());
        assertEquals(.4,r.values()[1][0]);
        var v = GeneticConditionalCli.read(p.resolve("V_rg.tsv"),List.of("A:B","A:C","B:C"),new HashMap<>());
        assertEquals(.0004,v.values()[0][1],1e-15);
        try (var table = PhmTables.open(p.resolve("differences.tsv"))) {
            var row = table.getRecords().get(0);
            assertEquals(.3,PhmTables.number(row,"difference"),1e-15);
            assertEquals(Math.sqrt(.0432+.0402-.0008),PhmTables.number(row,"se"),1e-15);
        }
        assertTrue(Files.readString(p.resolve("manifest.yaml")).contains("joint_delta"));
    }

    @Test void preservesLogTailWhenPValueUnderflows() throws IOException {
        Path p = run(0,null,S,"A:A",1e-6);
        try (var table = PhmTables.open(p.resolve("correlations.tsv"))) {
            for (var row : table) {
                assertEquals(0,PhmTables.number(row,"p"));
                assertTrue(PhmTables.number(row,"neg_log10_p") > 1000);
            }
        }
    }

    @Test void singularVIsExplicit() throws IOException {
        Path p = run(0,null,S,"A:A",0);
        assertFalse(Files.exists(p.resolve("differences.tsv")));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("3 zero"));
        try (var table = PhmTables.open(p.resolve("correlations.tsv"))) {
            for (var row : table) {
                assertEquals(0,PhmTables.number(row,"se"));
                assertEquals("NA",row.get("p"));
            }
        }
    }

    @Test void invalidContrastsCannotProducePartialResults() throws IOException {
        for (String c : List.of("","id\tB:A\tA:C\n","id\tA:B\tA:B\n","id\tA:B\tA:C\nid\tA:C\tB:C\n",
                "x\tA:B\tC:D\n","id\tA:C\tB:C\textra\n"))
            run(2,HEADER+c,S,"A:A",1);
    }

    @Test void missingWrongOrderAndInvalidCovariance() throws IOException {
        run(3,null,null,"A:A",1);
        run(2,null,S,"B:B",1);
        run(2,null,S,"A:A",-1);
        run(2,null,S.replace("A\t1","A\t0"),"A:A",1);
    }
}
