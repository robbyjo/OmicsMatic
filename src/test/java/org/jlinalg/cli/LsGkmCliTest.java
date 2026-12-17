/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class LsGkmCliTest {
    @TempDir Path dir;

    private static final String HEADER = "group\tid\tlabel\tscore\n";
    private static final String MATRIX = """
            id label partition A B C D
            B -1 train 0 1 0 1
            D -1 test 0 1 0 1
            A +1 train 1 0 1 0
            C 1 test 1 0 1 0
            """;

    private Path run(String op, String content, int code, String... options) throws Exception {
        Path path = Files.createTempDirectory(dir,"case");
        Path source = path.resolve("in.tsv"), result = path.resolve("out");
        if (content != null) Files.writeString(source,content.replace(' ','\t'));
        var args = new ArrayList<>(List.of(op,"--input",source.toString(),"--out",result.toString()));
        args.addAll(List.of(options));
        var buf = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buf)) {
            int rc = LsGkmCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,rc,buf::toString);
        }
        if (code != 0) {
            assertTrue(buf.toString().contains(code == 2 ? "FAIL2" : "SKIP3"),buf::toString);
            try (var products = Files.list(result)) {
                assertTrue(products.noneMatch(f -> f.toString().endsWith(".tsv")));
            }
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains(code == 2 ? "FAIL2" : "SKIP3"));
        }
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        return result;
    }

    private String[] values(String rows) throws Exception {
        Path p = run("evaluate",HEADER+rows,0);
        return Files.readAllLines(p.resolve("performance.tsv")).get(1).split("\t");
    }

    @Test void tiesAndSignedZero() throws Exception {
        var r = values("g a -1 -0.0\ng b +1 0\ng c -1 0");
        assertArrayEquals(new String[]{"g","1","2","1","1"},java.util.Arrays.copyOf(r,5));
        assertEquals(.5,Double.parseDouble(r[5]));
        assertEquals(1./3,Double.parseDouble(r[6]),1e-15);
        assertEquals(1./3,Double.parseDouble(r[7]),1e-15);
    }

    @Test void reverseRanking() throws Exception {
        var r = values("g p 1 -4\ng n -1 -2");
        assertEquals(0,Double.parseDouble(r[5]));
        assertEquals(1-Math.log(2),Double.parseDouble(r[6]),1e-15);
        assertEquals(.5,Double.parseDouble(r[7]));
    }

    @Test void mixedBlocks() throws Exception {
        var r = values("g a 1 2\ng b -1 1\ng c 1 1\ng d -1 0");
        assertEquals("3",r[3]);
        assertEquals("1",r[4]);
        assertEquals(.875,Double.parseDouble(r[5]));
        assertEquals(.75+Math.log(3)/8,Double.parseDouble(r[6]),1e-15);
        assertEquals(.5+1./3,Double.parseDouble(r[7]),1e-15);
    }

    @Test void groupIsolation() throws Exception {
        Path p = run("evaluate",HEADER+"a p 1 3\nb p 1 1\nb n -1 5\na n -1 0",0);
        var summaries = Files.readAllLines(p.resolve("performance.tsv"));
        assertEquals(3,summaries.size());
        assertEquals("1.0",summaries.get(1).split("\t")[5]);
        assertEquals("0.0",summaries.get(2).split("\t")[5]);
        assertEquals(5,Files.readAllLines(p.resolve("curve.tsv")).size());
    }

    @ParameterizedTest @ValueSource(strings={"","g a 1 0","g a -1 0","g a 1 3\ng a -1 2",
            "g a 1 1\ng b 0 0","g a 1 1\ng b -1 NaN","g a 1 1\ng b -1 Infinity",
            "g a 1 1\ng b -1","g a 1 1\ng  -1 2","g a 1 1\ng b -1 2\nh d 1 3"})
    void invalidScores(String rows) throws Exception {
        run("evaluate",HEADER+rows,2);
    }

    @Test void rankDeficientMatrixAndRefit() throws Exception {
        Path p = run("fit",MATRIX,0);
        Path q = run("fit",MATRIX,0,"--refit","true");
        for (String name : List.of("curve.tsv","scores.tsv","performance.tsv")) {
            assertEquals(-1L,Files.mismatch(p.resolve(name),q.resolve(name)));
        }
        assertEquals(List.of("id\tlabel\traw\tsix_digits","C\t1\t1.0\t1.0","D\t-1\t-1.0\t-1.0"),
                Files.readAllLines(p.resolve("scores.tsv")));
        assertEquals(2,Files.readAllLines(p.resolve("models.tsv")).size());
        assertEquals(3,Files.readAllLines(q.resolve("models.tsv")).size());
        assertTrue(Files.readString(q.resolve("WARNINGS.md")).contains("type 4"));
    }

    @Test void holdoutLabelsNeverTrain() throws Exception {
        var a = run("fit",MATRIX,0);
        var b = run("fit",MATRIX.replace("D -1","D 1").replace("C 1","C -1"),0);
        for (String f : List.of("models.tsv","support.tsv")) assertEquals(-1L,Files.mismatch(a.resolve(f),b.resolve(f)));
        assertEquals("0.0",Files.readAllLines(b.resolve("performance.tsv")).get(1).split("\t")[5]);
    }

    @ParameterizedTest @ValueSource(strings={"A +1 train|A -1 train","D -1 test|D 1 test",
            "A +1 train|B +1 train","C 1 test|E 1 test","C 1 test|C 1 unknown",
            "A +1 train 1|A +1 train 0","B -1 train 0|B -1 train NaN",
            "B -1 train 0|B -1 train 2","B -1 train 0|B -1 train 0.1",
            "B -1 train 0|B -1 train Infinity","A B C D|A B C C","id label|label id",
            "C 1 test 1 0 1 0|","B -1 train 0 1 0 1|B -1 train 0 1 0"})
    void malformedMatrices(String pair) throws Exception {
        var s = pair.split("\\|",-1);
        run("fit",MATRIX.replace(s[0],s[1]),2);
    }

    @Test void indefiniteMatrix() throws Exception {
        run("fit",MATRIX.replace("A +1 train 1 0","A +1 train 1 0.5")
                .replace("B -1 train 0","B -1 train 0.5"),2);
    }

    @ParameterizedTest @ValueSource(strings={"fit","evaluate"})
    void absentInput(String op) throws Exception { run(op,null,3); }
}
