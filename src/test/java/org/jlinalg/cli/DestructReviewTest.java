/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DestructReviewTest {
    @TempDir Path dir;
    static final String B = "prediction_id\tchromosome_1\tstrand_1\tposition_1\tchromosome_2\tstrand_2\tposition_2\ttype\tnum_reads\tnum_unique_reads\tnum_split\n";
    Path put(String name,String data) throws Exception {return Files.writeString(dir.resolve(name),data);}
    int run(String... options) {
        try (var s=new PrintStream(new ByteArrayOutputStream())) {return DestructReview.run(options,s,s);}
    }
    @Test void populationSpecificityPrecedesTheThresholdAndKeepsBothBreakends() throws Exception {
        Path b=put("bp.tsv",B+"0\t1\t+\t30\t2\t-\t10\ttranslocation\t3\t2\t1\n"
                +"1\tchr1\t-\t30\t1\t+\t10\tdeletion\t3\t3\t0\n"
                +"2\t6\t+\t5\t2\t-\t7\ttranslocation\t1\t1\t0\n"
                +"3\t8\t-\t30\t13\t-\t20\ttranslocation\t2\t2\t0\n"
                +"4\tGL0001\t+\t8\t1\t-\t9\ttranslocation\t1\t1\t0\n");
        Path roster=put("roster.tsv","library\tpopulation\nA1\tA\nA2\tA\nB1\tB\nC1\tC\nD1\tD\n");
        Path lib=put("lib.tsv","prediction_id\tlibrary\tnum_reads\tnum_unique_reads\n"
                +"0\tA1\t2\t1\n0\tA2\t1\t1\n1\tA1\t2\t2\n1\tB1\t1\t1\n"
                +"2\tB1\t1\t1\n3\tC1\t2\t2\n4\tD1\t1\t1\n");
        List<String> base=List.of("--profile","p011","--breakpoints",b.toString(),"--libraries",lib.toString(),"--populations",roster.toString());
        var args=new ArrayList<>(base);args.addAll(List.of("--out",dir.resolve("one").toString()));
        assertEquals(0,run(args.toArray(String[]::new)));
        var t=Files.readAllLines(dir.resolve("one/results/predictions.tsv"));
        assertEquals(6,t.size());
        assertTrue(t.get(1).endsWith("1\tA\t3\t2\tNA\toutside\tNA\tnum_reads\t3\tSELECTED"));
        assertTrue(t.get(2).endsWith("2\tNA\t3\t3\tNA\toutside\t20\tnum_reads\t3\tSHARED"));
        assertTrue(t.get(3).endsWith("MIXED_BREAKENDS")); assertTrue(t.get(4).endsWith("IMPLICATED_CHROMOSOMES"));
        assertTrue(t.get(5).endsWith("NONCANONICAL"));
        assertEquals(2,Files.readAllLines(dir.resolve("one/results/selected.tsv")).size());
        args=new ArrayList<>(base);args.addAll(List.of("--support-column","num_unique_reads","--out",dir.resolve("two").toString()));
        assertEquals(0,run(args.toArray(String[]::new)));
        assertEquals(1,Files.readAllLines(dir.resolve("two/results/selected.tsv")).size());
    }

    @Test void firstCommentAcrossPredictionsCountsCellsOncePerLibrary() throws Exception {
        Path b=put("bp.tsv", B+"0\t1\t+\t100\t1\t-\t200\tdeletion\t4\t2\t3\n"
                +"1\t2\t-\t40\t2\t+\t20\tdeletion\t1\t1\t0\n");
        Path r=put("reads.csv","prediction_id,library,cell_id,comment\n"
                +"91,COLO320DM_T0,C3,shared-comment\n0,COLO320DM_T0,C2,shared-comment\n"
                +"0,COLO320DM_T0,C1,\"read,one\"\n0,COLO320DM_T0,C1,read-two\n"
                +"0,COLO320DM_T0,C2,read-three\n1,COLO320DM_2month_DMSO,C2,read-three\n");
        assertEquals(0,run("--profile","p011","--read-cells",r.toString(),"--breakpoints",b.toString(),
                "--support-column","evidence_reads","--out",dir.resolve("result").toString()));
        var t=Files.readAllLines(dir.resolve("result/results/predictions.tsv"));
        assertTrue(t.get(1).endsWith("1\tT0\t3\tNA\t2\toutside\t100\tevidence_reads\t3\tSELECTED"));
        assertTrue(t.get(2).endsWith("NO_EVIDENCE"));
        assertEquals("0\tCOLO320DM_T0\tT0\t3\tNA\t2",Files.readAllLines(dir.resolve("result/results/library_support.tsv")).get(1));
    }

    @Test void preservesSparseUnknownsFailsIncompleteJoinsAndSkipsMissingInputs() throws Exception {
        Path b=put("bp.tsv",B+"0\t1\t+\t11\t1\t-\t14\tdeletion\t3\t2\t0\n");
        Path l=put("lib.tsv","prediction_id\tlibrary_id\tnum_reads\tnum_unique_reads\n0\ttumour\t2\t1\n");
        Path m=put("map.tsv","library\tpopulation\ntumour\tTumour\nnormal\tNormal\n");
        assertEquals(2,run("--breakpoints",b.toString(),"--libraries",l.toString(),"--populations",m.toString(),"--out",dir.resolve("bad").toString()));
        assertFalse(Files.exists(dir.resolve("bad/results")));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("aggregate counts"));
        assertEquals(3,run("--breakpoints",b.toString(),"--libraries",dir.resolve("missing.tsv").toString(),"--populations",m.toString(),"--out",dir.resolve("skip").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        assertEquals(0,run("--help"));
    }
}
