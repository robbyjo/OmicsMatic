/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DorotheaCliTest {
    @TempDir Path directory;
    private static final String HEADER="tf\tconfidence\ttarget\tmor\n";
    private static final String TABLE=HEADER+"R\tC\tG\t-1\nR\tA\tG\t1\nR\tA\tG\t1\nH\tD\tR\t-1\n"
            +"G\tB\tG\t1\nL\tE\tZ\t1\nR\tE\tW\t1\nA\tA\tB\t-1\n";
    private int run(String destination,Path refs,String... options) {
        var args=new ArrayList<>(List.of("annotate","--out",directory.resolve(destination).toString(),"--regulons",refs.toString()));
        args.addAll(List.of(options));
        try(var sink=new PrintStream(OutputStream.nullOutputStream())) { return DorotheaCli.run(args.toArray(String[]::new),sink,sink); }
    }
    private Path file(String name,String contents) throws Exception { return Files.writeString(directory.resolve(name),contents); }
    private List<String> lines(String path) throws Exception { return Files.readAllLines(directory.resolve(path)); }

    @Test void annotatedRowsKeepOrderedDuplicateSignedEvidenceAndSelfLoops() throws Exception {
        Path refs=file("regulons.tsv",TABLE), genes=file("genes.tsv","gene\nG\nR\nL\nabsent\nG\n");
        assertEquals(0,run("out",refs,"--genes",genes.toString(),"--collection","human-global"));
        assertEquals(List.of("tf\tconfidence\ttarget\tmor\tquery_overlap","R\tC\tG\t-1\tBOTH",
                "R\tA\tG\t1\tBOTH","R\tA\tG\t1\tBOTH","H\tD\tR\t-1\tTARGET","G\tB\tG\t1\tBOTH"),
                lines("out/annotations.tsv"));
        assertEquals(List.of("gene\tsource_tf_rows\tsource_target_rows\tretained_tf_rows\tretained_target_rows\tdistinct_targets\tdistinct_regulators\tstatus",
                "G\t1\t4\t1\t4\t1\t2\tMATCHED","R\t4\t1\t3\t1\t1\t1\tMATCHED","L\t1\t0\t0\t0\t0\t0\tBELOW_CONFIDENCE",
                "absent\t0\t0\t0\t0\t0\t0\tABSENT"),lines("out/query-summary.tsv"));
        assertEquals(List.of("confidence\tsource_positive\tsource_negative\tselected_positive\tselected_negative\treported_positive\treported_negative",
                "A\t2\t1\t2\t1\t2\t0","B\t1\t0\t1\t0\t1\t0","C\t0\t1\t0\t1\t0\t1",
                "D\t0\t1\t0\t1\t0\t1","E\t2\t0\t0\t0\t0\t0"),lines("out/confidence-counts.tsv"));
        String warnings=Files.readString(directory.resolve("out/WARNINGS.md"));
        assertTrue(warnings.contains("1 repeated annotation records and 1 directed pairs with both regulatory signs"));
        assertTrue(warnings.contains("1 query symbols were absent and 1 appeared only below"));
    }

    @Test void optionalQueryExportsTheRequestedCumulativeGrades() throws Exception {
        Path refs=file("regulons.tsv",TABLE);
        int[] counts={3,4,5,6,8};
        for (int i=0;i<5;i++) {
            String grade=String.valueOf((char)('A'+i));
            assertEquals(0,run(grade,refs,"--collection","human-pancancer","--min-confidence",grade));
            List<String> rows=lines(grade+"/annotations.tsv");
            assertEquals(1+counts[i],rows.size());
            assertTrue(rows.stream().skip(1).allMatch(r->r.endsWith("\tALL")));
            assertFalse(Files.exists(directory.resolve(grade+"/query-summary.tsv")));
        }
    }

    @Test void matchesExactSymbolsAndNeverSwapsTheRegulatorAndTarget() throws Exception {
        Path refs=file("table",HEADER+"FOO\tA\tBar\t-1\nBar\tB\tFOO\t1\n");
        Path list=file("query","gene\nFOO\nbar\n");
        assertEquals(0,run("result",refs,"--collection","human-global","--genes",list.toString()));
        assertEquals(List.of("tf\tconfidence\ttarget\tmor\tquery_overlap","FOO\tA\tBar\t-1\tTF","Bar\tB\tFOO\t1\tTARGET"),lines("result/annotations.tsv"));
        assertEquals("bar\t0\t0\t0\t0\t0\t0\tABSENT",lines("result/query-summary.tsv").get(2));
    }

    @Test void readsGzipByHeaderAndPreservesSuppliedModeAndSourceOrder() throws Exception {
        Path refs=directory.resolve("test.tsv.gz");
        try(var z=new GZIPOutputStream(Files.newOutputStream(refs))) {
            z.write(("\ufeffextra\ttarget\tmor\ttf\tconfidence\n1\tZ\t+1.0\tAA\tD\n2\tAA\t-1.0\tZ\tB\n").getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0,run("zip",refs,"--collection","human-global"));
        assertEquals(List.of("tf\tconfidence\ttarget\tmor\tquery_overlap","AA\tD\tZ\t+1.0\tALL","Z\tB\tAA\t-1.0\tALL"),
                lines("zip/annotations.tsv"));
        assertTrue(Files.readString(directory.resolve("zip/manifest.yaml")).contains("user-declared collection"));
    }

    @Test void rejectsInvalidRowsOutsideQueryAndLeavesNoPartialAnnotation() throws Exception {
        Path genes=file("only","gene\nR\n");
        int i=0;
        for(String bad:List.of("X\tA;B\tY\t1","X\tF\tY\t1","X\tA\tY\t0","X\tE\tY\t0.5",
                "X\tD\tY\tNA","NA\tA\tY\t1","X\tA\t\t-1")) {
            String dest="bad"+i++;
            Path refs=file("table"+i,HEADER+"R\tA\tG\t1\n"+bad+"\n");
            assertEquals(2,run(dest,refs,"--collection","human-pancancer","--genes",genes.toString()));
            assertFalse(Files.exists(directory.resolve(dest+"/annotations.tsv")));
            assertTrue(Files.readString(directory.resolve(dest+"/WARNINGS.md")).contains("FAIL2"));
        }
    }

    @Test void missingFilesEmptyQueriesAndInvalidCollectionHaveActionableOutcomes() throws Exception {
        Path refs=file("refs.tsv",TABLE);
        assertEquals(3,run("missing",directory.resolve("absent"),"--collection","human-global"));
        assertEquals(2,run("unknown",refs,"--collection","mouse"));
        assertEquals(2,run("no-input-context",refs));
        assertEquals(2,run("invalid-cutoff",refs,"--collection","human-global","--min-confidence","A,B"));
        Path empty=file("empty.tsv","gene\n");
        assertEquals(2,run("empty",refs,"--collection","human-global","--genes",empty.toString()));
        Path none=file("none.tsv","gene\nNONE\n");
        assertEquals(0,run("zero",refs,"--collection","human-global","--genes",none.toString()));
        assertEquals(1,lines("zero/annotations.tsv").size());
        assertTrue(Files.readString(directory.resolve("zero/WARNINGS.md")).contains("No eligible source rows matched"));
        assertEquals(2,run("zero",refs,"--collection","human-global"));
    }
}
