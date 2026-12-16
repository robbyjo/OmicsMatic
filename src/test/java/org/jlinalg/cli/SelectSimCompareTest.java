/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SelectSimCompareTest {
    @TempDir Path tmp;
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();
    private final StringBuilder data = new StringBuilder("arm\trun\tSFE_1\tSFE_2\twES\tnFDR2\n");

    private void add(String gene, int p, int m, double primary, double met, double nullDelta, boolean nullHits) {
        for (String arm : List.of("P","M","null_P","null_M")) {
            for (int run=1;run<=10;run++) {
                boolean hit = switch (arm) {
                    case "P" -> run <= p;
                    case "M" -> run <= m;
                    default -> nullHits && run <= 4;
                };
                double value = switch (arm) {
                    case "P" -> primary;
                    case "M" -> met;
                    case "null_M" -> nullDelta;
                    default -> 0;
                };
                String key = run % 2 == 0 ? "Z\t" + gene : gene + "\tZ";
                data.append(arm).append('\t').append(run).append('\t').append(key).append('\t')
                        .append(value).append('\t').append(hit ? "0.25" : "0.25001").append('\n');
            }
        }
    }
    private void execute(String body) throws Exception {
        SelectSimCompare.run(Files.writeString(tmp.resolve("input.tsv"),body),tmp,manifest,warnings);
    }
    private Map<String,String> row(String file, String key) throws IOException {
        try (var table = AnalysisFileSupport.open(tmp.resolve(file))) {
            for (var r : table) if (r.get(0).equals(key)) return r.toMap();
        }
        throw new AssertionError("Missing " + key);
    }
    @Test void separatesArticleAndNotebookRules() throws Exception {
        add("A",6,1,-5,1,1,true);
        add("B",2,6,-5,1,1,true);
        add("C",7,6,-1,5,1,true);
        add("D",1,6,0,1,1,true);
        add("E",1,6,0,4,1,true);
        add("F",0,0,0,4,4,true);
        execute(data.toString());
        assertEquals("P_specific",row("pairs.tsv","A").get("category"));
        assertEquals("PM_enriched",row("pairs.tsv","B").get("category"));
        assertEquals("M_specific",row("pairs.tsv","B").get("notebook_sensitivity"));
        assertEquals("PM_switch",row("pairs.tsv","C").get("notebook_sensitivity"));
        assertEquals("selected",row("pairs.tsv","D").get("category"));
        assertEquals("M_specific",row("pairs.tsv","E").get("category"));
        assertEquals("selected",row("pairs.tsv","E").get("notebook_sensitivity"));
        assertEquals("false",row("background.tsv","F").get("main_included"));
        assertEquals("true",row("background.tsv","F").get("notebook_included"));
        assertEquals("5",row("thresholds.tsv","main").get("n"));
        assertEquals("6",row("thresholds.tsv","notebook_sensitivity").get("n"));
        assertEquals(1,manifest.get("two_hit_boundary"));
        assertEquals(3,manifest.get("category_differences"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("boundary")));
    }
    @Test void nullMeansUseDifferentRunSets() throws Exception {
        add("A",0,1,1,-2,0,true);
        String modified = data.toString().replace("null_M\t1\tA\tZ\t0.0","null_M\t1\tA\tZ\t10.0");
        execute(modified);
        assertEquals("1.0",row("background.tsv","A").get("null_M_mean"));
        assertEquals("2.5",row("background.tsv","A").get("null_M_hit_mean"));
        assertEquals("-3.0",row("pairs.tsv","A").get("delta"));
        assertEquals("PM_enriched",row("pairs.tsv","A").get("category"));
    }
    @Test void missingRunValuesNeverBecomeZeros() throws Exception {
        add("A",9,1,-5,0,0,true);
        add("B",1,6,0,4,1,true);
        add("C",6,1,1,5,1,true);
        String s = data.toString().replace("P\t1\tA\tZ\t-5.0","P\t1\tA\tZ\tNA")
                .replace("null_M\t1\tB\tZ\t1.0","null_M\t1\tB\tZ\tNaN")
                .replace("M\t10\tZ\tC\t5.0\t0.25001","M\t10\tZ\tC\t5.0\tNA");
        execute(s);
        assertEquals("NA",row("pairs.tsv","A").get("category"));
        assertEquals("NA",row("pairs.tsv","C").get("notebook_sensitivity"));
        assertEquals("false",row("background.tsv","B").get("main_included"));
        assertEquals("3",row("background.tsv","B").get("null_M_usable_hits"));
        assertEquals(2,manifest.get("unclassified_incomplete_hits"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("incomplete")));
    }
    @Test void noSignificantNullArmMeansNoNotebookThreshold() throws Exception {
        add("A",6,0,0,2,0,false);
        execute(data.toString());
        assertEquals("NA",row("thresholds.tsv","notebook_sensitivity").get("cutoff"));
        assertEquals("NA",row("pairs.tsv","A").get("notebook_sensitivity"));
        assertEquals("P_specific",row("pairs.tsv","A").get("category"));
    }
    @Test void rejectsDuplicateOrReversedPairs() {
        add("A",6,0,0,2,0,false);
        for (String pair : List.of("A\tZ","Z\tA"))
            assertThrows(IOException.class,() -> execute(data+"P\t1\t"+pair+"\t0\t1\n"));
    }
    @Test void rejectsBadRunArmFdrOrScore() {
        add("A",6,0,0,2,0,false);
        for (String bad : List.of("P\t11\tA\tZ\t0\t0","other\t1\tA\tZ\t0\t0","P\t1\tA\tZ\t0\t1.5",
                "P\t1\tA\tZ\t0\t-0.01","P\t1\tA\tZ\tInfinity\t0.1","P\t1\tA\tA\t0\t0"))
            assertThrows(IOException.class,() -> execute(data.toString().replace("P\t1\tA\tZ\t0.0\t0.25",bad)));
    }
    @Test void rejectsMissingArmRun() {
        add("A",6,0,0,2,0,false);
        assertThrows(IOException.class,() -> execute(data.substring(0,data.lastIndexOf("null_M\t10"))));
    }
    @Test void quantileVersusEvenRounding() {
        var sample = new ArrayList<Double>();
        for (int i=150;i>=1;i--) sample.add((double)i);
        assertEquals(148.51,SelectSimCompare.cutoff(sample,false),1e-12);
        assertEquals(148,SelectSimCompare.cutoff(sample,true));
        assertEquals(50,SelectSimCompare.cutoff(new ArrayList<>(sample.subList(0,50)),true));
        assertTrue(Double.isNaN(SelectSimCompare.cutoff(new ArrayList<>(),false)));
    }
}
