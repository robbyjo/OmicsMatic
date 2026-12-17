/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class CancerProfilesCliTest {
    @TempDir Path root;
    static final String HEADER="symbol\tdrugs_late_phase\tdrugs_early_phase\tdepmap_cell_lines\treported_tractability\treported_priority\n";
    static final String GENES=HEADER+"A\tL\tE\t0\tX\tColorectal,Pancancer\nB\tNA\t\t\tY\t\nC\t\tE2\t2\t\t\n";
    static final String EVIDENCE="symbol\tdrug_type\tcategory\tsupport\n";
    static final String SCORE="symbol\ttumor_type\tpriority_score\n";
    static final String FITNESS="symbol\tmodel_name\tscaled_BF\ttissue\n";

    private String table(String name,String text) throws IOException {
        return Files.writeString(root.resolve(name),text).toString();
    }

    private Path run(int expected,String genes,String... flags) throws Exception {
        Path out=root.resolve("result");
        var input=genes==null?root.resolve("missing").toString():table("genes",genes);
        var args=new ArrayList<>(List.of("annotate","--input",input,"--out",out.toString()));
        args.addAll(Arrays.asList(flags));
        var buffer=new ByteArrayOutputStream();
        try (var stream=new PrintStream(buffer,true,StandardCharsets.UTF_8)) {
            int actual=CancerProfilesCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,actual,buffer.toString(StandardCharsets.UTF_8));
        }
        if (expected!=0) {
            String marker=expected==2?"FAIL2":"SKIP3";
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertTrue(buffer.toString(StandardCharsets.UTF_8).contains(marker));
            assertFalse(Files.exists(out.resolve("profiles.tsv")));
            assertFalse(Files.exists(out.resolve("target_drugs.tsv")));
        }
        return out;
    }

    @Test void queryOrderAndUnmatchedSymbols() throws Exception {
        Path out=run(0,GENES,"--query",table("query","symbol\nC\nB\nUnknown\nA\n"));
        var profiles=Files.readAllLines(out.resolve("profiles.tsv"));
        assertEquals(5,profiles.size());
        assertTrue(profiles.get(3).startsWith("Unknown\tfalse\t"));
        assertTrue(profiles.get(4).contains("\t0\tX\t"));
        var associations=Files.readAllLines(out.resolve("target_drugs.tsv"));
        assertEquals(3,associations.size());
        assertEquals("C\t\t\tE2\t",associations.get(1));
        assertEquals("A\t\tL\tE\t",associations.get(2));
    }

    @Test void modalitiesRemainDistinctAndPrioritiesAreComparedAsSets() throws Exception {
        Path out=run(0,GENES,"--tractability",table("tr",EVIDENCE+"A\tAntibody\tY\tq\n"+
                "A\tSmall molecules/compounds\tX\ts\nB\tAntibody\tY\tlonger\n"),
                "--priority",table("p",SCORE+"A\tPancancer\t4\nA\tColorectal Carcinoma\t12\nD\tOutside\t70\n"));
        var summary=Files.readAllLines(out.resolve("summary_check.tsv"));
        assertTrue(summary.get(1).contains("\tY,X\tsummary_subset\t"));
        assertTrue(summary.get(1).endsWith("\tPancancer,Colorectal\tmatch"));
        assertTrue(Files.readAllLines(out.resolve("tractability_ab.tsv")).get(1).startsWith("B\t"));
        assertEquals("A\tX\ts",Files.readAllLines(out.resolve("tractability_sm.tsv")).get(1));
        assertEquals("A\tColorectal Carcinoma\t12.0",Files.readAllLines(out.resolve("priority.tsv")).get(1));
    }

    @Test void fitnessIncludesBoundaryAndCountsRows() throws Exception {
        Path out=run(0,GENES,"--fitness",table("f",FITNESS+"C\tm\t-2\tT\nA\tq\t-2\tT\n"+
                "A\tq\t-2\tT\nA\tx\t-3\tZ\nA\ty\t-1.999\tZ\nC\tq\tNA\tT\n"));
        var hits=Files.readAllLines(out.resolve("fitness.tsv"));
        assertEquals(5,hits.size());
        assertEquals("A\tx\t-3.0\tZ\t\t\t\t1\t3",hits.get(1));
        assertEquals("A\tq\t-2.0\tT\t\t\t\t2\t3",hits.get(2));
        assertEquals("C\tm\t-2.0\tT\t\t\t\t1\t1",hits.get(4));
    }

    @Test void missingPrimary() throws Exception { run(3,null); }
    @Test void missingOptional() throws Exception { run(3,GENES,"--priority",root.resolve("absent").toString()); }
    @Test void emptyInput() throws Exception { run(2,HEADER); }
    @Test void repeatedGene() throws Exception { run(2,GENES+"A\t\t\t\t\t\n"); }
    @Test void cutoffWithoutScores() throws Exception { run(2,GENES,"--max-fitness","-4"); }
    @Test void missingColumns() throws Exception { run(2,"symbol\nA\n"); }
    @Test void repeatedQuery() throws Exception { run(2,GENES,"--query",table("q","symbol\nA\nA\n")); }
    @Test void repeatedModality() throws Exception {
        run(2,GENES,"--tractability",table("t",EVIDENCE+"A\tAntibody\tX\tq\nA\tAntibody\tZ\ts\n"));
    }
    @Test void badModality() throws Exception {
        run(2,GENES,"--tractability",table("t",EVIDENCE+"A\tunknown\tX\tq\n"));
    }
    @ParameterizedTest @ValueSource(strings={"-1","2.3","unknown","Infinity"})
    void invalidCount(String value) throws Exception { run(2,HEADER+"X\t\t\t"+value+"\t\t\n"); }
    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","NA",""})
    void invalidPriority(String value) throws Exception {
        run(2,GENES,"--priority",table("scores",SCORE+"A\tTumor\t"+value+"\n"));
    }
}
