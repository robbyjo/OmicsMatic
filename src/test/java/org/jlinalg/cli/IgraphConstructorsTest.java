package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IgraphConstructorsTest {
    @TempDir Path root;
    private Path input(String name,String text) throws IOException { return Files.writeString(root.resolve(name),text); }
    private Path out() { return root.resolve("result"); }
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();
    private int run(String... args) { return IgraphCli.run(args,System.out,new PrintStream(error)); }
    private List<String> result(String n) throws IOException { return Files.readAllLines(out().resolve(n+".tsv")); }

    @Test void weightedBipartitePreservesRowMajorOrderIsolatesAndCutoffBoundary() throws IOException {
        Path m=input("m","name\tX\tY\tZ\nA\t1.3\t1.29\t-2\nB\t0\t2\t1.3\nC\t0\t0\t0\n");
        assertEquals(0,run("incidence","--mode","weighted","--matrix",m.toString(),"--min-weight","1.3","--out",out().toString()));
        assertEquals(List.of("from\tto\tweight","A\tX\t1.3","B\tY\t2","B\tZ\t1.3"),result("edges"));
        assertEquals(List.of("name\ttype","A\tFALSE","B\tFALSE","C\tFALSE","X\tTRUE","Y\tTRUE","Z\tTRUE"),result("vertices"));
        assertEquals(List.of("name\tin\tout\tall","A\t1\t1\t1","B\t2\t2\t2","C\t0\t0\t0","X\t1\t1\t1","Y\t1\t1\t1","Z\t1\t1\t1"),result("degree"));
        Path strict=root.resolve("strict");
        assertEquals(0,run("incidence","--mode","weighted","--matrix",m.toString(),"--min-weight","1.3","--threshold","strict","--out",strict.toString()));
        assertEquals(List.of("from\tto\tweight","B\tY\t2"),Files.readAllLines(strict.resolve("edges.tsv")));
    }

    @Test void binaryReciprocalEdgesUseIndicesAndAllowRepeatedNamesOnDifferentSides() throws IOException {
        Path m=input("m","name\tA\tB\nA\t-2\t0\nZ\t0\t2\n");
        assertEquals(0,run("incidence","--matrix",m.toString(),"--mode","binary","--directed","true","--direction","all","--out",out().toString()));
        assertEquals(List.of("from\tto","A\tA","A\tA","Z\tB","B\tZ"),result("edges"));
        assertEquals(List.of("name\tin\tout\tall","A\t1\t1\t2","Z\t1\t1\t2","A\t1\t1\t2","B\t1\t1\t2"),result("degree"));
    }

    @Test void weightedReverseAndHistoricalReciprocalBehavior() throws IOException {
        Path m=input("m","name\tcol\nrow\t-4\n");
        assertEquals(0,run("incidence","--matrix",m.toString(),"--mode","weighted","--directed","true","--direction","in","--out",out().toString()));
        assertEquals(List.of("from\tto\tweight","col\trow\t-4"),result("edges"));
        Path one=root.resolve("reciprocal");
        assertEquals(0,run("incidence","--matrix",m.toString(),"--mode","weighted","--directed","true","--out",one.toString()));
        assertEquals(List.of("from\tto\tweight","row\tcol\t-4","col\trow\t0"),Files.readAllLines(one.resolve("edges.tsv")));
        assertTrue(Files.isRegularFile(one.resolve("WARNINGS.md")));
        Path two=input("two","name\tx\ty\nr\t1\t2\n");
        assertEquals(2,run("incidence","--matrix",two.toString(),"--mode","weighted","--directed","true","--out",root.resolve("invalid").toString()));
        assertFalse(Files.exists(root.resolve("invalid")));
    }

    @Test void directedParallelLoopsVertexOrderAndEscapedAttributes() throws IOException {
        Path e=input("e","from\tto\timportance\tlabel\nb\ta\t2\tline\\nname\nb\ta\t3\t\\N\na\ta\t0\t\n");
        Path v=input("v","name\tannot\na\t\\N\nb\ttext\\ttab\nc\t\\\\N\n");
        assertEquals(0,run("edges","--edges",e.toString(),"--vertices",v.toString(),"--directed","true","--out",out().toString()));
        assertEquals(Files.readAllLines(e),result("edges"));assertEquals(Files.readAllLines(v),result("vertices"));
        assertEquals(List.of("name\tin\tout\tall","a\t3\t1\t4","b\t0\t2\t2","c\t0\t0\t0"),result("degree"));
    }

    @Test void undirectedCanonicalEndpointsDegreeAndTrueIsolatesWhenLoopCountingIsOff() throws IOException {
        Path e=input("e","from\tto\na\tc\nc\ta\nb\tb\n");
        Path v=input("v","name\nc\nb\na\nz\n");
        assertEquals(0,run("edges","--edges",e.toString(),"--vertices",v.toString(),"--directed","false","--loops","false","--out",out().toString()));
        assertEquals(List.of("from\tto","c\ta","c\ta","b\tb"),result("edges"));
        assertEquals(List.of("name\tin\tout\tall","c\t2\t2\t2","b\t0\t0\t0","a\t2\t2\t2","z\t0\t0\t0"),result("degree"));
        assertTrue(Files.readString(out().resolve("manifest.yaml")).contains("isolates: 1"));
    }

    @Test void inferredOrderSkipsNoVerticesDuringPruningAndReportsMissingNameConversion() throws IOException {
        Path e=input("e","from\tto\tw\nA\tB\t1\nC\tB\t2\n\\N\tD\t1\nA\tNA\t1\n");
        assertEquals(0,run("edges","--edges",e.toString(),"--weight-field","w","--min-weight","2","--directed","true","--out",out().toString()));
        assertEquals(List.of("name","A","C","NA","B","D"),result("vertices"));
        assertEquals(List.of("from\tto\tw","C\tB\t2"),result("edges"));
        assertTrue(Files.readString(out().resolve("WARNINGS.md")).contains("literal name NA"));
    }

    @Test void explicitBipartiteTypesAndMismatchFailures() throws IOException {
        Path e=input("e","from\tto\na\tb\n"), v=input("v","name\ttype\na\tFALSE\nb\tTRUE\n");
        assertEquals(0,run("edges","--edges",e.toString(),"--vertices",v.toString(),"--bipartite","true","--directed","false","--out",out().toString()));
        for(String table:List.of("name\ttype\na\tFALSE\nb\tFALSE\n","name\ttype\na\tFALSE\n","name\ttype\na\tFALSE\na\tTRUE\n")) {
            Path x=input("bad-vertices",table);
            assertEquals(2,run("edges","--edges",e.toString(),"--vertices",x.toString(),"--bipartite","true","--directed","false","--out",root.resolve("invalid").toString()));
            assertFalse(Files.exists(root.resolve("invalid")));
        }
    }

    @Test void invalidCellsNeverBecomeNonedgesOrUsableResults() throws IOException {
        for(String value:List.of("\\N","NaN","+Infinity","")) {
            Path m=input("m","name\tx\nr\t"+value+"\n");
            assertEquals(2,run("incidence","--matrix",m.toString(),"--mode","binary","--out",out().toString()));
            assertFalse(Files.exists(out()));
        }
        assertEquals(3,run("edges","--edges",root.resolve("absent").toString(),"--directed","true","--out",out().toString()));
        assertEquals(0,run("--help"));
    }
}
