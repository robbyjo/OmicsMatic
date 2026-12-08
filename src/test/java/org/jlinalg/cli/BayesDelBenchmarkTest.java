/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BayesDelBenchmarkTest {
    @TempDir Path dir;
    int run(String op,String input,String out,String... opts) throws IOException {
        var args=new ArrayList<>(List.of(op,"--input",dir.resolve(input).toString(),"--out",dir.resolve(out).toString()));
        args.addAll(List.of(opts));
        try(var sink=new PrintStream(OutputStream.nullOutputStream())) { return BayesDelCli.run(args.toArray(String[]::new),sink,sink); }
    }
    @Test void tiedUnitMaximaMissingScoresAndPartialRecallAreAuditable() throws IOException {
        Files.writeString(dir.resolve("x"),"id\ty\tx\na\t1\t9\na\t1\t4\nb\t0\t8\nc\t1\t8\nd\t1\t8\ne\t0\t6\nf\t1\t.\n");
        assertEquals(0,run("benchmark","x","out","--unit","id","--label","y","--score","x","--max-positives","2"));
        String[] s=Files.readAllLines(dir.resolve("out/metrics.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"all","6","1","3","2"},Arrays.copyOf(s,5));
        assertEquals(2.5/3,Double.parseDouble(s[5]),1e-14);
        assertEquals(5d/6,Double.parseDouble(s[6]),1e-14);
        assertEquals(.875,Double.parseDouble(s[8]),1e-14);
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("missing"));
    }
    @Test void invalidInputsLeaveNoPartialTablesAndMissingInputSkips() throws IOException {
        Files.writeString(dir.resolve("x"),"id\ty\tx\na\t1\t.1\na\t0\t.2\n");
        assertEquals(2,run("benchmark","x","bad","--unit","id","--label","y","--score","x"));
        assertFalse(Files.exists(dir.resolve("bad/metrics.tsv")));
        assertEquals(3,run("benchmark","missing","skip","--label","y","--score","x"));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
    }
    @Test void signAndTailFollowThePublishedContingencyContrast() throws IOException {
        Files.writeString(dir.resolve("counts"),"phenotype\tmodel\ta\tb\tc\td\nonset\tx\t8\t2\t4\t6\nonset\ty\t4\t4\t4\t4\nonset\tz\t0\t1\t2\t3\n");
        assertEquals(0,run("severity-odds","counts","out"));
        String[] pair=Files.readAllLines(dir.resolve("out/pairwise.tsv")).get(2).split("\t");
        assertEquals(Math.log(6)/Math.sqrt(1d/8+1d/2+.25+1d/6+1),Double.parseDouble(pair[3]),1e-14);
        assertEquals(Double.parseDouble(pair[4]),Double.parseDouble(pair[5]),2e-15);
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("Zero contingency"));
    }
    @Test void historicalThresholdsAreInclusiveAndTiedToTheirScoreFlavor() throws IOException {
        double[] x={-.36,-.35,-.18,-.17,.129,.13,.27,.5};
        String[] expect={"BP4_moderate","BP4_supporting","BP4_supporting","indeterminate","indeterminate","PP3_supporting","PP3_moderate","PP3_strong"};
        for(int i=0;i<x.length;i++) assertEquals(expect[i],BayesDelBenchmark.bin(x[i]));
        Files.writeString(dir.resolve("x"),"score\n0.15\n");
        assertEquals(2,run("evidence","x","invalid","--score","score","--model","addAF"));
        assertEquals(0,run("evidence","x","audit","--score","score","--model","addAF","--scheme","p174-display"));
        assertTrue(Files.readString(dir.resolve("audit/WARNINGS.md")).contains("paper only"));
    }
    @Test void originalVcfPreservesVepAlleleNumberAndUnscoredAlternates() throws IOException {
        Path input=dir.resolve("out.vcf");
        Files.writeString(input,"##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|ALLELE_NUM|Feature|Consequence|BayesDel\">\n13\t12\tv1\tT\tC,G\t.\t.\tCSQ=G|2|ENST|missense_variant|,C|1|ENST|missense_variant|0.14\n");
        var warnings=new ArrayList<String>();var manifest=new HashMap<String,Object>();
        BayesDelOriginal.summarize(input,dir,manifest,warnings);
        assertEquals(1L,manifest.get("unscored_alternates"));
        assertTrue(Files.readString(dir.resolve("annotations.tsv")).contains("v1\tT\tC\t1\tC\tENST\tmissense_variant\t0.14"));
    }
}
