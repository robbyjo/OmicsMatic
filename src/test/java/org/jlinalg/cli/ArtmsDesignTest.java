/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ArtmsDesignTest {
    @TempDir Path dir;
    private Path evidence, keys;
    private int number;

    @BeforeEach void input() throws IOException {
        var design = new StringBuilder("RawFile\tIsotopeLabelType\tCondition\tBioReplicate\tRun\n");
        var data = new StringBuilder("Raw file\tProteins\tLeading razor protein\tModified sequence\tCharge\tIntensity\n");
        // Log2 intensities. The constant controls pin each run's median to 18.
        int[][] target = {{20,23,26},{21,26,28},{25,27,29}};
        for (int g=0; g<3; g++) {
            char group = "ABC".charAt(g);
            for (int i=0; i<3; i++) {
                int subject = (i+g)%3;
                String raw = "raw"+group+i;
                design.append(raw+"\tL\t"+group+"\tS"+subject+"\tR"+group+i+"\n");
                int[] values = {target[g][subject],18,15};
                for (int j=0; j<3; j++)
                    data.append(raw+"\tP"+j+"\tP"+j+"\t_X"+j+"_\t2\t"+(1<<values[j])+"\n");
            }
        }
        // This unrelated group must be removed before checking balance or normalizing.
        design.append("extra\tL\tD\tS0\tRD\n");
        data.append("extra\tP0\tP0\t_X0_\t2\t4096\n");
        evidence = Files.writeString(dir.resolve("evidence"),data);
        keys = Files.writeString(dir.resolve("keys"),design);
    }

    private Path invoke(int code, String design, String contrasts) throws IOException {
        Path input = Files.writeString(dir.resolve("contrasts"),contrasts);
        Path output = dir.resolve("test"+number++);
        var args = new ArrayList<>(List.of("quantify-native","--evidence",evidence.toString(),
                "--keys",keys.toString(),"--contrasts",input.toString(),"--out",output.toString()));
        if (design!=null) args.addAll(List.of("--design",design));
        var text = new ByteArrayOutputStream();
        try (var log = new PrintStream(text)) {
            assertEquals(code,ArtmsCli.run(args.toArray(String[]::new),log,log),text.toString());
        }
        if (code!=0) {
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2"));
            for (String f : List.of("results","msstats-input.tsv","contrast-weights.tsv"))
                assertFalse(Files.exists(output.resolve(f)),f);
        } else {
            assertFalse(Files.readString(output.resolve("msstats-input.tsv")).contains("\tD\t"));
            for (String f : List.of("experiment-power.tsv","sample-size.tsv"))
                assertFalse(Files.exists(output.resolve("results").resolve(f)),f);
        }
        return output.resolve("results");
    }

    private static void check(Path results, String label, double effect, double se, int df) throws IOException {
        var hits = Files.readAllLines(results.resolve("finite-tests.tsv")).stream()
                .filter(row -> row.startsWith("P0\t"+label+"\t")).toList();
        assertEquals(1,hits.size(),label);
        String[] row = hits.get(0).split("\t");
        assertEquals(effect,Double.parseDouble(row[2]),1e-9);
        assertEquals(se,Double.parseDouble(row[3]),1e-6);
        assertEquals(df,Double.parseDouble(row[5]),0);
    }

    @Test void pairsBySubjectRatherThanInputOrder() throws IOException {
        // The three within-subject B-A differences are 1, 3, 2.
        Path results = invoke(0,"paired","B-A\n");
        check(results,"B-A",2,Math.sqrt(1.0/3),2);
        assertFalse(Files.readString(results.getParent().resolve("msstats-input.tsv")).contains("\tC\t"));
    }

    @Test void multiplePairsShareTheJointFit() throws IOException {
        // Removing row and column means leaves residual SS 10/3 on four df.
        Path results = invoke(0,"paired","B-A\nA-C\n");
        check(results,"B-A",2,Math.sqrt(5.0/9),4);
        check(results,"A-C",-4,Math.sqrt(5.0/9),4);
    }

    @Test void weightedContrastsFollowColumnNamesAndKeepZeroWeightGroups() throws IOException {
        Path results = invoke(0,"paired","Label\tC\tA\tB\nmean\t0.5\t-1\t0.5\nreverse\t0\t1\t-1\n");
        check(results,"mean",3,Math.sqrt(5.0/12),4);
        check(results,"reverse",-2,Math.sqrt(5.0/9),4);
        Path single = invoke(0,"paired","Label\tA\tB\tC\nreverse\t1\t-1\t0\n");
        check(single,"reverse",-2,Math.sqrt(5.0/9),4);
    }

    @Test void independentJointModelRequiresGlobalSubjectIds() throws IOException {
        invoke(2,null,"B-A\n");
        invoke(2,"independent","B-A\nA-C\n");
        Files.writeString(keys,Files.readString(keys).replaceAll("\t([ABC])\tS","\t$1\t$1S"));
        invoke(2,"paired","B-A\nA-C\n");
        Path results = invoke(0,"independent","B-A\nA-C\n");
        // Within-condition SS = 18 + 26 + 8 on six df.
        check(results,"B-A",2,Math.sqrt(52.0/9),6);
        check(results,"A-C",-4,Math.sqrt(52.0/9),6);
    }

    @Test void pairedRosterRejectsMissingOrDuplicateSubjectCondition() throws IOException {
        String original = Files.readString(keys);
        Files.writeString(keys,original.replace("rawB0\tL\tB\tS1\tRB0\n",""));
        invoke(2,"paired","A-B\n");
        Files.writeString(keys,original.replace("B\tS1\tRB0","B\tS2\tRB0"));
        invoke(2,"paired","A-B\n");
        Files.writeString(keys,original.replace("\tRB0\n","\tRA0\n"));
        invoke(2,"paired","A-B\n");
    }

    @Test void cannotLoseASelectedRunDuringFilteringOrSummarization() throws IOException {
        String original = Files.readString(evidence);
        Files.writeString(evidence,original.replace("rawA0\tP","rawA0\tREV__P"));
        invoke(2,"paired","A-B\nB-C\n");
        // Ones remain in the prepared table but fall below the summary cutoff.
        Files.write(evidence,original.lines().map(row -> row.startsWith("rawA0\t")
                ? row.replaceFirst("\\d+$","1") : row).toList());
        invoke(2,"paired","A-B\nB-C\n");
    }

    @Test void malformedOrAmbiguousContrastsDoNotPublishTables() throws IOException {
        for (String bad : List.of("A-B\nA-B","A-B\nA-Z","A-B\nA-A","A-B\nB\tA",
                "Label\tA\tB\nx\t1\t-1\nx\t-1\t1","Label\tA\tA\nx\t1\t-1",
                "Label\tA\tB\nx\t1\t-0.5","Label\tA\tB\nx\t0\t0","Label\tA\tB\nx\tNaN\t-1",
                "Label\tA\tB\nx\t1","Label\tA\tZ\nx\t1\t-1"))
            invoke(2,"paired",bad);
    }

    @Test void keepsSparsePairsInSourceTableAndCountsOnlyNonzeroTerms() throws IOException {
        // P3 has only S0 in common between A and B, all three between A and C.
        // Two extra stable features keep all run medians fixed at 18.
        var more = new StringBuilder();
        for (int g=0;g<3;g++) for (int i=0;i<3;i++) {
            String raw = "raw"+"ABC".charAt(g)+i;
            int subject = (i+g)%3;
            more.append(raw+"\tQ\tQ\t_Q_\t2\t262144\n");
            more.append(raw+"\tU\tU\t_U_\t2\t32768\n");
            if (g!=1 || subject==0)
                more.append(raw+"\tP3\tP3\t_Y_\t2\t"+(1<<(19+subject+g*(subject+1)))+"\n");
        }
        Files.writeString(evidence,more,StandardOpenOption.APPEND);
        Path p=invoke(0,"paired","Label\tA\tB\tC\nfirst\t-1\t1\t0\nsecond\t-1\t0\t1\n");
        var support=Files.readAllLines(p.resolve("paired-support.tsv"));
        assertTrue(support.contains("P3\tfirst\t1"));
        assertTrue(support.contains("P3\tsecond\t3"));
        assertTrue(Files.readString(p.resolve("comparisons.tsv")).contains("P3\tfirst\t"));
        assertFalse(Files.readString(p.resolve("finite-tests.tsv")).contains("P3\tfirst\t"));
        assertTrue(Files.readString(p.resolve("finite-tests.tsv")).contains("P3\tsecond\t"));
    }

    @Test void pairedDesignRejectsOneSubjectAndImplicitMatrices() throws IOException {
        invoke(2,null,"Label\tA\tB\ndelta\t-1\t1\n");
        invoke(2,"automatic","B-A\n");
        Files.write(keys,Files.readAllLines(keys).stream().filter(s -> s.startsWith("Raw")
                || s.contains("\tS0\t")).toList());
        invoke(2,"paired","B-A\n");
    }
}
