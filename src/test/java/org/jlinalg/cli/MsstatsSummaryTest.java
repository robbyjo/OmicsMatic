/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MsstatsSummaryTest {
    @TempDir Path dir;
    private static final String HEADER="ProteinName\tPeptideSequence\tPrecursorCharge\tFragmentIon\t"
            +"ProductCharge\tIsotopeLabelType\tCondition\tBioReplicate\tRun\tFraction\tIntensity\n";
    private static String row(String protein,String feature,int run,int value) {
        return protein+"\t"+feature+"\t2\tNA\tNA\tL\t"+(run<=2 ? "A" : "B")+"\t"+run+"\tR"+run+"\t1\t"+value+"\n";
    }
    private static String example() {
        StringBuilder text=new StringBuilder(HEADER);
        int[] base={16,16,32,256};
        for (int r=4;r>0;r--) {
            text.append(row("X","p",r,base[r-1]));
            text.append(row("X","q",r,16*base[r-1]));
        }
        return text.toString();
    }
    private Path input(String text) throws IOException {
        return Files.writeString(dir.resolve("input.tsv"),text);
    }
    private int index;
    private Path output() { return dir.resolve("summary"+index); }
    private String summarize(Path input,int code,String... options) {
        var args=new ArrayList<>(List.of("summarize-native","--features",input.toString(),"--out",output().toString()));
        args.addAll(List.of(options));
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes)) {
            int rc=MsstatsCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,rc,bytes.toString());
        }
        return bytes.toString();
    }
    private double[] estimates() throws IOException {
        return Files.readAllLines(output().resolve("results/protein-runs.tsv")).stream().skip(1)
                .mapToDouble(s->Double.parseDouble(s.split("\t")[2])).toArray();
    }

    @Test void balancesDesignAndRejectsOverwrite() throws Exception {
        var path=input(example());
        summarize(path,0,"--normalization","none");
        assertArrayEquals(new double[]{6,6,7,10},estimates(),1e-12);
        summarize(path,2);
        assertArrayEquals(new double[]{6,6,7,10},estimates(),1e-12);
    }

    @Test void defaultEqualizesMediansOfGzipArtmsColumns() throws Exception {
        Path gz=dir.resolve("input.tsv.gz");
        try (var stream=new GZIPOutputStream(Files.newOutputStream(gz))) {
            stream.write(example().replace("PeptideSequence","PeptideModifiedSequence")
                    .getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        summarize(gz,0);
        assertArrayEquals(new double[]{6.5,6.5,6.5,6.5},estimates(),1e-12);
    }

    @Test void sparseSingleFeatureDoesNotFabricateAnUnobservedRun() throws Exception {
        String text=example()+row("Y","a",1,32)+row("Y","a",3,64)+row("Y","a",4,128)
                +row("Z","b",1,128)+row("Z","b",2,256);
        summarize(input(text),0,"--normalization","none");
        var lines=Files.readAllLines(output().resolve("results/protein-runs.tsv"));
        assertEquals(3,lines.stream().filter(s->s.contains("\tY\t")).count());
        assertFalse(lines.stream().anyMatch(s->s.startsWith("2\tY\t") || s.contains("\tZ\t")));
        String warnings=Files.readString(output().resolve("WARNINGS.md"));
        assertTrue(warnings.contains("Balanced 1") && warnings.contains("Excluded 1") && warnings.contains("Omitted 1"),warnings);
    }

    @Test void quantilesInterpolatePartialDistributionsAndTies() throws Exception {
        double[][] values={{2,2,8},{4,Double.NaN,10}};
        MsstatsPolish.normalizeRanks(values);
        assertArrayEquals(new double[]{3.75,3.75,9},values[0],1e-12);
        assertArrayEquals(new double[]{3,Double.NaN,9},values[1],1e-12);
        assertThrows(IOException.class,()->MsstatsPolish.normalizeRanks(new double[][]{{3,Double.NaN}}));
    }

    @Test void gaussianAftMatchesSurvival() throws Exception {
        // survival::survreg(Surv(y, observed, type="left") ~ factor(run)+factor(feature), dist="gaussian")
        double[][] values={{4,6,7},{5,7,7},{6,6,8},{4,6,9},{3.96,6,7}};
        boolean[][] censored=new boolean[5][3];
        censored[4][0]=true;
        var fit=MsstatsAft.impute(values,censored);
        assertEquals(3.8806111918992374,values[4][0],1e-8);
        assertEquals(.5909491561183099,fit.scale(),1e-8);
        assertArrayEquals(new double[]{4,6,7},values[0],0);
        assertThrows(IOException.class,()->MsstatsAft.impute(new double[][]{{1,1},{1,1}},new boolean[2][2]));
    }

    @Test void rejectsAmbiguousFeaturesLabelsFractionsAndRuns() throws Exception {
        String raw=example();
        for (var bad:List.of(raw+row("X","p",1,64),raw+row("Y","p",1,64),
                raw.replaceFirst("\tL\t","\tH\t"),raw.replaceFirst("\tR4\t1\t","\tR4\t2\t"),
                raw.replaceFirst("\tB\t4\t","\tB\t5\t"))) {
            index++;
            String message=summarize(input(bad),2);
            assertTrue(message.contains("FAIL2") && Files.exists(output().resolve("WARNINGS.md")),message);
            assertFalse(Files.exists(output().resolve("results/protein-runs.tsv")));
        }
    }

    @Test void rejectsUndefinedCutoffOrNormalization() throws Exception {
        String flat=HEADER;
        for (int i=1;i<=4;i++) flat+=row("P","p",i,128);
        assertTrue(summarize(input(flat),2).contains("IQR"));
        index++;
        assertTrue(summarize(input(example()),2,"--normalization","typo").contains("quantile"));
    }

    @Test void missingInputGivesActionableSkip() {
        assertTrue(summarize(dir.resolve("missing.tsv"),3).contains("SKIP3"));
        assertFalse(Files.exists(output().resolve("results/protein-runs.tsv")));
    }
}
