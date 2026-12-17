/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class TosicaCliTest {
    @TempDir Path dir;
    private Path input, results;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    private static final String HEADER="cell_id\tstudy\ttruth\tprediction\n";
    private static final String DATA="""
            c1\ts1\tT cell\tT cell
            c2\ts1\tT cell\tB cell
            c3\ts1\tB cell\tB cell
            c4\ts1\tMacrophage\tUnknown
            c1\ts2\tT cell\tOther
            c2\ts2\tT cell\tT cell
            """;
    @BeforeEach void setup() throws IOException {
        input=dir.resolve("predictions.tsv");results=dir.resolve("scores");
        Files.writeString(input,HEADER+DATA);
    }
    private int run(String... args) {
        var stream=new PrintStream(messages);
        return TosicaCli.run(args,stream,stream);
    }
    private int score() { return run("metrics","--input",input.toString(),"--out",results.toString()); }
    private int train(String... extra) throws IOException {
        var ref=Files.writeString(dir.resolve("ref.h5ad"),"ref");
        var query=Files.writeString(dir.resolve("query.h5ad"),"query");
        var gmt=Files.writeString(dir.resolve("test.gmt"),"set\tna\tg1\n");
        var args=new ArrayList<>(List.of("benchmark","--reference",ref.toString(),"--query",query.toString(),
                "--pathways",gmt.toString(),"--out",results.toString(),"--python",dir.resolve("missing").toString()));
        Collections.addAll(args,extra);
        return run(args.toArray(String[]::new));
    }
    private String read(String file) throws IOException {return Files.readString(results.resolve(file));}
    private void invalid(String content) throws IOException {
        Files.writeString(input,content);
        assertEquals(2,score());
        assertFalse(Files.exists(results.resolve("metrics.tsv")));
        assertTrue(read("WARNINGS.md").contains("FAIL2"));
    }
    @Test void precisionRecallByStudy() throws IOException {
        assertEquals(0,score(),messages::toString);
        String s=read("metrics.tsv");
        assertTrue(s.contains("s1\tT cell\t2\t1\t1\t0\t1\t1.0\t0.5\t0.6666666666666666"));
        assertTrue(s.contains("s1\tB cell\t1\t2\t1\t1\t0\t0.5\t1.0\t0.6666666666666666"));
        assertTrue(s.contains("s2\tT cell\t2\t1\t1\t0\t1\t1.0\t0.5\t0.6666666666666666"));
        assertEquals(5,s.lines().count());
    }
    @Test void unassignedIsAMiss() throws IOException {
        assertEquals(0,score());
        assertTrue(read("metrics.tsv").contains("s1\tMacrophage\t1\t0\t0\t0\t1\tNA\t0.0\t0.0"));
        assertTrue(read("accuracy.tsv").contains("s1\t4\t2\t0.5\t1"));
        assertTrue(read("confusion.tsv").contains("s2\tT cell\tOther\t1"));
        assertTrue(read("WARNINGS.md").contains("1 Unknown"));
    }
    @Test void duplicateInsideOneStudy() throws IOException {invalid(HEADER+DATA+"c1\ts1\tA\tB\n");}
    @Test void noCells() throws IOException {invalid(HEADER);}
    @Test void missingHeader() throws IOException {invalid("study\ttruth\tprediction\ns\tA\tB\n");}
    @Test void duplicateHeader() throws IOException {invalid(HEADER.replace("study","truth")+DATA);}
    @Test void ragged() throws IOException {invalid(HEADER+DATA+"c\ts\tA\n");}
    @Test void missingLabel() throws IOException {invalid(HEADER+"c\ts\t\tB\n");}
    @Test void reservedTruth() throws IOException {invalid(HEADER+"c\ts\tUnknown\tB\n");}
    @Test void missingTable() throws IOException {
        Files.delete(input);assertEquals(3,score());assertTrue(read("WARNINGS.md").contains("SKIP3"));
    }
    @Test void missingPython() throws IOException {
        assertEquals(3,train());
        assertTrue(read("analysis-status.json").contains("\"exit_code\":3"));
        assertFalse(Files.exists(results.resolve("predictions.tsv")));
    }
    @Test void invalidThreshold() throws IOException {assertEquals(2,train("--cutoff","NaN"));}
    @Test void noFutureCheckpoint() throws IOException {assertEquals(2,train("--epochs","2","--checkpoint","2"));}
    @Test void conflictingMetadata() throws IOException {assertEquals(2,train("--study","Celltype"));}
    @Test void existingResultProtected() throws IOException {
        assertEquals(0,score());String first=read("metrics.tsv");
        assertEquals(2,score());assertEquals(first,read("metrics.tsv"));
    }
}
