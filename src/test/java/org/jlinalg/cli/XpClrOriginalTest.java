/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class XpClrOriginalTest {
    @TempDir Path temp;
    private int run(String... options) throws Exception {
        var args=new ArrayList<>(java.util.List.of(options));
        args.addAll(java.util.List.of("--out",temp.resolve("out").toString()));
        try(var log=new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return XpClrOriginal.run(args.toArray(String[]::new),log,log);
        }
    }
    @Test void missingOriginalProducesActionableSkip() throws Exception {
        assertEquals(3,run("scan-original","--runtime-version","1.1.2","--chr","2","--vcf","absent"));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("--python"));
        assertFalse(Files.exists(temp.resolve("out/scores.tsv")));
    }
    @Test void historicUnsupportedNumericOverrideFailsExplicitly() throws Exception {
        assertEquals(2,run("scan-original","--runtime-version","1.0.0","--chr","9","--max-snps","300"));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("1.1.2"));
    }
    @Test void classicObservesTrailingSpaceAndItsMissingCode() throws IOException {
        Path map=temp.resolve("m"),a=temp.resolve("a"),b=temp.resolve("b");
        Files.writeString(map,"s1 3 0.01 10 A G\ns2 3 0.02 20 A C\n");
        Files.writeString(a,"0 1 9 9 \n1 1 0 0 \n");Files.writeString(b,"1 0 \n0 0 \n");
        assertEquals(2,XpClrOriginal.checkText(map,a,b,"3",true));
        assertThrows(IOException.class,()->XpClrOriginal.checkText(map,a,b,"3",false));
        Files.writeString(a,"0 1 1 1 \n1 1 0 0 ");
        assertThrows(IOException.class,()->XpClrOriginal.checkText(map,a,b,"3",true));
        Files.writeString(a,"0 1 1 1\n1 1 0 0\n");
        assertThrows(IOException.class,()->XpClrOriginal.checkText(map,a,b,"3",true));
        Files.writeString(a,"0 1 -1 -1\n1 1 0 0\n");
        assertEquals(2,XpClrOriginal.checkText(map,a,b,"3",false));
        assertThrows(IOException.class,()->XpClrOriginal.checkText(map,a,b,"4",false));
    }
    @Test void genuineMissingAndInfinityAreRetainedAlongsideFiniteScores() throws IOException {
        Path table=temp.resolve("table");Files.writeString(table,"9 0 12 100 0.1 1.23 0.001\n9 1 4 200 0.2 inf 0.0\n");
        var m=new HashMap<String,Object>();var w=new ArrayList<String>();
        XpClrOriginal.checkResult(table,true,m,w);
        assertEquals(1,m.get("finite_raw_scores"));assertEquals(2,m.get("windows"));assertEquals(1,w.size());
        Files.writeString(table,"9 0 4 100 0.1 nan 0.0\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->XpClrOriginal.checkResult(table,true,m,w));
    }
    @Test void classicZeroMarkerScoresDoNotCountAsEvidence() throws IOException {
        Path table=temp.resolve("source-grid.tsv");
        Files.writeString(table,"9 0 1 36587.000000 0.000109 0.230092 0.000010\n9 1 0 41587.000000 0.000184 0.000000 0.150000\n");
        var m=new HashMap<String,Object>();var w=new ArrayList<String>();
        XpClrOriginal.checkResult(table,true,m,w);
        assertEquals(2,m.get("finite_raw_scores"));assertEquals(1,m.get("finite_nonempty_grid_points"));
        assertEquals(1,m.get("zero_snp_grid_points"));assertTrue(w.get(0).contains("zero SNPs"));
        Files.writeString(table,"9 1 0 41587.000000 0.000184 0.000000 0.150000\n");
        assertTrue(assertThrows(VariantScoreAnalysis.Unavailable.class,()->XpClrOriginal.checkResult(table,true,m,w))
                .getMessage().contains("All 1 classic grid points have zero SNPs"));
    }
    @Test void positiveChromosomeNumberRequiredByClassicAtoi() throws Exception {
        assertEquals(2,run("scan-legacy-original","--runtime-version","1.0","--chr","Chr9"));
        assertTrue(Files.readString(temp.resolve("out/WARNINGS.md")).contains("integer chromosome"));
    }
}
