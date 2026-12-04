/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CortoSsgseaCliTest {
    @TempDir Path dir;
    private int run(String matrix, String gmt, String name, String... opts) throws IOException {
        Path mat=Files.writeString(dir.resolve(name+".tsv"),matrix), sets=Files.writeString(dir.resolve(name+".gmt"),gmt);
        var args=new ArrayList<>(List.of("--method","corto-ssgsea","--matrix",mat.toString(),"--gene-sets",sets.toString(),
                "--out",dir.resolve(name).toString()));
        args.addAll(List.of(opts));
        var out=new PrintStream(new ByteArrayOutputStream());
        return SignatureScoreCli.run(args.toArray(String[]::new),out,out);
    }
    private static final String MATRIX="sample_id\ta\tb\tc\td\nA\t1\t2\t3\t1\nB\t1\t2\t4\t5\nC\t0\t2\t5\t3\n";
    private static final String SETS="g\tx\ta\ta\tb\tabsent\nh\tx\tc\td\n";
    @Test void reproducesScaledAndUnscaledCohortsAndRankTies() throws IOException {
        assertEquals(0,run(MATRIX,SETS,"scaled","--min-size","1"));
        assertEquals(0,run(MATRIX,SETS,"raw","--min-size","1","--cohort-scale","false"));
        for (String name:List.of("scaled","raw")) {
            var scores=Files.readAllLines(dir.resolve(name+"/scores.tsv"));
            assertEquals("sample_id\tg\th",scores.get(0));
            String[] a=scores.get(1).split("\t");
            assertEquals("A",a[0]);
            assertEquals(name.equals("scaled")?0.4769362762:-0.191663704,Double.parseDouble(a[1]),5e-10);
            assertEquals(name.equals("scaled")?-0.45062411:0.2243089229,Double.parseDouble(a[2]),5e-10);
            assertTrue(Files.readString(dir.resolve(name+"/coverage.tsv")).contains("g\t4\t3\t2\t2\t1\tretained"));
            assertTrue(Files.readString(dir.resolve(name+"/unmatched.tsv")).contains("g\tabsent"));
        }
        assertTrue(Files.readString(dir.resolve("scaled/manifest.yaml")).contains("Unnamed after R row scaling"));
    }
    @Test void preservesOriginalDropAndMatrixDimensionFailures() throws IOException {
        assertEquals(2,run(MATRIX,SETS,"none"));
        assertFalse(Files.exists(dir.resolve("none/scores.tsv")));
        assertTrue(Files.readString(dir.resolve("none/WARNINGS.md")).contains("No signature survives"));
        String one="sample_id\ta\tb\nSolo\t1\t2\n";
        assertEquals(2,run(one,SETS,"scaled1","--min-size","1"));
        assertEquals(0,run(one,SETS,"raw1","--min-size","1","--cohort-scale","false"));
        assertEquals(2,run("sample_id\ta\nA\t0\nB\t1\n",SETS,"oneGene","--min-size","1"));
        assertEquals(2,run(one,SETS,"raw1","--min-size","1","--cohort-scale","false"));
        assertTrue(Files.exists(dir.resolve("raw1/scores.tsv")));
    }
    @Test void preservesMissingAndInfiniteRanksAndEmptyMatchedGroup() throws IOException {
        String mat="sample_id\ta\tb\tc\td\nA\tNA\t1\t-Inf\t1\nB\tNaN\tInf\t0\t5\nC\tNA\t2\t3\t3\n";
        assertEquals(0,run(mat,SETS+"empty\tdesc\n","edge","--min-size","0","--cohort-scale","false"));
        String[] first=Files.readAllLines(dir.resolve("edge/scores.tsv")).get(1).split("\t");
        assertEquals(0.225312055,Double.parseDouble(first[1]),1e-9);
        assertEquals(-0.2516242212,Double.parseDouble(first[2]),1e-9);
        assertEquals("NaN",first[3]);
        assertEquals(0,run(mat,SETS,"scaledEdge","--min-size","1"));
        for(String line:Files.readAllLines(dir.resolve("scaledEdge/scores.tsv")).subList(1,4))
            assertEquals(0,Double.parseDouble(line.split("\t")[1]),0);
    }
    @Test void matchesOriginalRForNearlyTiedThreeSampleCohort() {
        double[][] samples = {{-0x1.de7146f2f0278p4}, {-0x1.e08050006dd0ep4}, {-0x1.e28f590deb7a5p4}};
        org.jlinalg.enrichment.CortoSsgsea.scaleCohort(samples);
        assertEquals(0x1.fffffffffff84p-1, samples[0][0]);
        assertEquals(0.0, samples[1][0]);
        assertEquals(-0x1.000000000003ep0, samples[2][0]);
    }
    @Test void countsDuplicateFeatureRowsAfterUniqueMembershipMinimum() throws IOException {
        String mat="sample_id\tb\ta\ta\nS\t2\t1\t1\nT\t2\t1\t1\n";
        assertEquals(0,run(mat,"N\tdesc\ta\ta\na\tdesc\tb\n","duplicates","--min-size","1","--cohort-scale","false"));
        assertTrue(Files.readString(dir.resolve("duplicates/coverage.tsv")).contains("N\t2\t1\t1\t2\t0\tretained"));
        assertEquals(-0.4506241100,Double.parseDouble(Files.readAllLines(dir.resolve("duplicates/scores.tsv")).get(1).split("\t")[1]),1e-9);
    }
}
