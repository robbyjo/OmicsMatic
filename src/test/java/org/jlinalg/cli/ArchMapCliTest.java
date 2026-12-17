/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ArchMapCliTest {
    @TempDir Path tmp;
    Path ref,query,means,posterior,out;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();

    @BeforeEach void fixture() throws IOException {
        ref=tmp.resolve("ref");
        query=tmp.resolve("query");
        means=tmp.resolve("means");
        posterior=tmp.resolve("posterior");
        out=tmp.resolve("out");
        Files.writeString(query,"cell\tx\ty\nq1\t0\t0\nq2\t1\t0\n");
        var matrix=new StringBuilder("cell\tlabel\ttrain\tx\ty\n");
        for (int i=0;i<16;i++) matrix.append("r").append(i).append(i<5?"\tA\t1":"\tB\t0").append("\t0\t0\n");
        Files.writeString(ref,matrix);
        Files.writeString(means,"component\tx\ty\na\t-1\t0\nb\t1\t0\nc\t0\t-1\nd\t0\t1\n");
        Files.writeString(posterior,"cell\ta\tb\tc\td\nq2\t0\t1\t0\t0\nq1\t0.25\t0.25\t0.25\t0.25\n");
    }
    private int run(String... args) {
        var ps=new PrintStream(messages);
        return ArchMapCli.run(args,ps,ps);
    }
    private int transfer() {
        return run("transfer","--reference",ref.toString(),"--query",query.toString(),"--out",out.toString());
    }
    private int score() {
        return run("mahalanobis","--query",query.toString(),"--centroids",means.toString(),
                "--posterior",posterior.toString(),"--out",out.toString());
    }
    private String[] first(String file) throws IOException {return Files.readAllLines(out.resolve(file)).get(1).split("\t");}
    private void failed() throws IOException {
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(out.resolve("predictions.tsv")));
        assertFalse(Files.exists(out.resolve("mahalanobis.tsv")));
    }

    @Test void distinctClassifierAndAtlasVotes() throws IOException {
        assertEquals(0,transfer(),messages::toString);
        var row=first("predictions.tsv");
        assertEquals("A",row[1]);
        assertEquals("5",row[2]);
        assertEquals("B",row[3]);
        assertEquals(2.0/3,Double.parseDouble(row[4]),1e-12);
        assertEquals("false",row[6]);
        assertEquals("true",row[9]);
        assertTrue(messages.toString().contains("boundary_tie"));
    }
    @Test void rejectUncertainAndResolveClassTie() throws IOException {
        var rows=Files.readAllLines(ref);
        for (int i=1;i<=16;i++) rows.set(i,"r"+i+"\t"+"BACA".charAt(i%3)+"\t1\t0\t0");
        // First five training labels A C B A C tie. LabelEncoder orders A first.
        Files.write(ref,rows);
        assertEquals(0,transfer());
        var row=first("predictions.tsv");
        assertEquals("A",row[1]);
        assertEquals("true",row[6]);
        assertEquals("Unknown",row[7]);
        assertEquals("Unknown",row[8]);
    }
    @Test void componentMeanAndQueryOrder() throws IOException {
        assertEquals(0,score(),messages::toString);
        var row=first("mahalanobis.tsv");
        assertEquals("q1",row[0]);
        assertEquals(Math.sqrt(1.5)/4,Double.parseDouble(row[1]),1e-12);
        assertEquals(1,Double.parseDouble(row[2]),1e-6);
    }
    @Test void singularCovariance() throws IOException {
        Files.writeString(means,"component\tx\ty\na\t-1\t0\nb\t1\t0\nc\t0\t0\nd\t0\t0\n");
        assertEquals(0,score());
        assertTrue(messages.toString().contains("pseudoinverse"));
        assertEquals(Math.sqrt(1.5)/8,Double.parseDouble(first("mahalanobis.tsv")[1]),1e-12);
    }
    @Test void constantDistances() throws IOException {
        Files.writeString(query,"cell\tx\ty\nq1\t1\t0\nq2\t-1\t0\n");
        Files.writeString(posterior,"cell\ta\tb\tc\td\nq1\t0\t1\t0\t0\nq2\t1\t0\t0\t0\n");
        assertEquals(0,score());
        assertTrue(messages.toString().contains("Constant"));
        assertEquals(0,Double.parseDouble(first("mahalanobis.tsv")[2]));
    }
    @Test void missingInput() throws IOException {
        ref=tmp.resolve("absent");
        assertEquals(3,transfer());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("predictions.tsv")));
    }
    @Test void reorderedComponents() throws IOException {
        Files.writeString(posterior,Files.readString(posterior).replace("a\tb","b\ta"));
        assertEquals(2,score());
        failed();
    }
    @Test void missingCell() throws IOException {
        Files.writeString(posterior,Files.readString(posterior).replace("q2","q3"));
        assertEquals(2,score());
        failed();
    }
    @Test void invalidDistribution() throws IOException {
        Files.writeString(posterior,Files.readString(posterior).replace("0.25","0.35"));
        assertEquals(2,score());
        failed();
    }
    @Test void invalidAxes() throws IOException {
        Files.writeString(query,"cell\ty\tx\nq1\t0\t1\n");
        assertEquals(2,transfer());
        failed();
    }
    @Test void duplicateCell() throws IOException {
        Files.writeString(query,Files.readString(query).replace("q1","q2"));
        assertEquals(2,transfer());
        failed();
    }
    @Test void tooFewTrainingRows() throws IOException {
        Files.writeString(ref,Files.readString(ref).replace("A\t1","A\t0"));
        assertEquals(2,transfer());
        failed();
    }
    @Test void nonfiniteCoordinates() throws IOException {
        Files.writeString(query,"cell\tx\ty\nq1\t0\tNaN\n");
        assertEquals(2,transfer());
        failed();
    }
}
