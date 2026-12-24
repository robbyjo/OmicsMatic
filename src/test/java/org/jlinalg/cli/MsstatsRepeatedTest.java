/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MsstatsRepeatedTest {
    @TempDir Path tmp;
    private final StringBuilder runs = new StringBuilder("Protein\tRUN\tGROUP\tSUBJECT\tLogIntensities\n");

    private void group(String protein, String condition, String prefix, int injections, double... means) {
        for (int i=0; i<means.length; i++) {
            String subject = prefix + i;
            for (int k=0; k<injections; k++) {
                double y = means[i] + k - (injections - 1) / 2.0;
                runs.append(protein).append('\t').append(condition).append(subject).append('_').append(k)
                        .append('\t').append(condition).append('\t').append(subject).append('\t').append(y).append('\n');
            }
        }
    }

    private Map<String,String[]> fit() throws Exception {
        Path input = Files.writeString(tmp.resolve("runs.tsv"),runs);
        Path contrast = Files.writeString(tmp.resolve("contrasts.tsv"),"Label\tA\tB\nB-A\t-1\t1\nA-B\t1\t-1\n");
        Path out = tmp.resolve("out");
        var terminal = new ByteArrayOutputStream();
        try (var stream = new PrintStream(terminal,true,StandardCharsets.UTF_8)) {
            int code = JLinAlgCli.run(new String[]{"msstats","compare-native","--runs",input.toString(),
                    "--contrasts",contrast.toString(),"--out",out.toString()},stream,stream);
            assertEquals(0,code,terminal::toString);
        }
        var lines = Files.readAllLines(out.resolve("results/comparisons.tsv"));
        assertEquals(MsstatsFixedEffects.HEADER,lines.get(0));
        Map<String,String[]> result = new HashMap<>();
        for (String line : lines.subList(1,lines.size())) {
            String[] row = line.split("\t",-1);
            assertEquals(13,row.length);
            assertNull(result.put(row[0]+"/"+row[1],row));
        }
        return result;
    }

    private static void check(String[] row, double effect, double se, int df, double p, double adjusted) {
        assertNotNull(row);
        // Allow numerical optimization error in the variance components.
        assertEquals(effect,Double.parseDouble(row[2]),1e-8);
        assertEquals(se,Double.parseDouble(row[3]),1e-5);
        assertEquals(effect/se,Double.parseDouble(row[4]),2e-5);
        assertEquals(df,Double.parseDouble(row[5]));
        assertEquals(p,Double.parseDouble(row[6]),1e-5);
        assertEquals(adjusted,Double.parseDouble(row[7]),2e-5);
        assertEquals("NA",row[8]);
    }

    @Test void pairedDifferencesCancelSubjectOffsetsAndAdjustAcrossProteins() throws Exception {
        group("p","A","S",1,9,13,17);
        group("p","B","S",1,9,15,21);
        group("q","A","S",1,9,13,17);
        group("q","B","S",1,7,13,19);
        var rows = fit();
        assertEquals(4,rows.size());
        // Differences (0,2,4) and (-2,0,2) have sample variance 4. Subject means
        // have variance 25, so the random intercept variance is strictly positive.
        // DF = 6 - (2 + 3 - 1). Two-sided t(2) tail at sqrt(3) is 1 - sqrt(3/5).
        double se = Math.sqrt(4.0/3), p = 1-Math.sqrt(3.0/5);
        check(rows.get("p/B-A"),2,se,2,p,2*p);
        check(rows.get("p/A-B"),-2,se,2,p,2*p);
        check(rows.get("q/B-A"),0,se,2,1,1);
        check(rows.get("q/A-B"),0,se,2,1,1);
    }

    @Test void independentTechnicalReplicatesUseBetweenSubjectUncertainty() throws Exception {
        group("p","A","X",2,9,11,13);
        group("p","B","Y",2,13,15,17);
        var rows = fit();
        assertEquals(2,rows.size());
        // Each condition has three subject means with sample variance 4. Within
        // subject variance is 0.5. The difference has variance 4/3 + 4/3.
        // MSstats uses DF = 12 - 6 and the two-sided t(6) tail at sqrt(6).
        double se = Math.sqrt(8.0/3), p = 1-43/(32*Math.sqrt(2));
        check(rows.get("p/B-A"),4,se,6,p,p);
        check(rows.get("p/A-B"),-4,se,6,p,p);
    }

    @Test void pairedTechnicalReplicatesRetainSubjectByConditionVariation() throws Exception {
        group("p","A","S",2,9,13,17);
        group("p","B","S",2,9,15,21);
        var rows = fit();
        assertEquals(2,rows.size());
        // Mean squares for subjects, condition-by-subject and residual are
        // 100, 4 and 0.5. Both variance components are interior. The paired
        // SE uses the three mean differences, while DF = 12 - 6 observed cells.
        // At sqrt(3), the two-sided t(6) tail is 1 - sqrt(3)/2.
        double se = Math.sqrt(4.0/3), p = 1-Math.sqrt(3)/2;
        check(rows.get("p/B-A"),2,se,6,p,p);
        check(rows.get("p/A-B"),-2,se,6,p,p);
    }

    @Test void missingProteinObservationsChangeModelWithoutChangingStudyDesign() throws Exception {
        // Same run labels. Missing one injection leaves a singleton cell only for q.
        for (String id : new String[]{"p","q"}) {
            group(id,"A","S",2,9,13,17);
            group(id,"B","S",2,9,15,21);
        }
        int start=runs.indexOf("q\tAS0_1");
        runs.replace(runs.indexOf("\t9.5",start)+1,runs.indexOf("\n",start),"NA");
        var rows=fit();
        assertEquals(6,Double.parseDouble(rows.get("p/B-A")[5]));
        assertEquals(7,Double.parseDouble(rows.get("q/B-A")[5]));
        var models=Files.readString(tmp.resolve("out/results/models.tsv"));
        assertTrue(models.contains("p\tsubject+condition:subject\t12\t3\t2\t6\t6\t"));
        assertTrue(models.contains("q\tsubject\t11\t3\t2\t6\t7\t"));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("single and replicated"));
    }

    @Test void missingPairsNeverProduceAnIndependentTest() throws Exception {
        group("paired","A","S",1,9,13,17);
        group("paired","B","S",1,9,15,21);
        group("noPairs","A","X",1,2,4,6);
        group("noPairs","B","Y",1,5,7,11);
        var rows=fit();
        assertEquals("NA",rows.get("noPairs/B-A")[6]);
        assertEquals("NA",rows.get("noPairs/B-A")[7]);
        assertEquals(rows.get("paired/B-A")[6],rows.get("paired/B-A")[7]);
        assertTrue(Files.readString(tmp.resolve("out/results/models.tsv")).contains("unidentifiable"));
    }

    @Test void disconnectedBlocksUseTheRankOfTheObservedDesign() throws Exception {
        // Two disjoint sets of subjects, every subject belonging to one condition.
        // The other protein establishes a paired run roster. The two variance
        // components coincide for this protein, but the comparison is estimable.
        group("paired","A","S",2,9,13,17);
        group("paired","B","S",2,9,15,21);
        group("unpaired","A","X",2,9,11,13);
        group("unpaired","B","Y",2,13,15,17);
        var row=fit().get("unpaired/B-A");
        assertEquals(6,Double.parseDouble(row[5]));
        assertEquals(Math.sqrt(8.0/3),Double.parseDouble(row[3]),1e-5);
        assertTrue(Files.readString(tmp.resolve("out/results/models.tsv")).contains("aliasedComponents"));
    }

    @Test void warnsWhenZeroIsAlsoALocalMinimum() throws Exception {
        // Incomplete pairing makes zero variance a competing boundary fit.
        group("x","A","S",1,19.2,20.05,20.1,21.9,21.3,22.2);
        runs.append("x\tB3\tB\tS3\t18.6\nx\tB4\tB\tS4\t19.1\nx\tB5\tB\tS5\t18.6\n");
        var row=fit().get("x/B-A");
        assertEquals(2,Double.parseDouble(row[5]));
        assertTrue(Double.parseDouble(row[2]) < -2.6);
        assertTrue(Files.readString(tmp.resolve("out/results/models.tsv")).contains("competingZero"));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("local optimum"));
    }
}
