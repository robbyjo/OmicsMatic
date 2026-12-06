/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AmpliconSeqWorkflowTest {
    @TempDir Path temp;
    private static final String HEAD = "ID\tChromosome\tAmpliconStart\tAmpliconEnd\tTargetStart\tTargetEnd\n";

    private int run(String... args) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            return AmpliconSeqCli.run(args, stream, stream);
        }
    }

    @Test void panelUsesReferenceOrderClosedEndpointsAndGlobalCyclicGroups() throws Exception {
        Path fai = Files.writeString(temp.resolve("ref.fai"),"chrZ\t500\t0\t60\t61\nchrA\t500\t0\t60\t61\n");
        Path csv = Files.writeString(temp.resolve("amp.csv"),HEAD.replace('\t',',')
            + "separate,chrA,100,200,101,199\nright,chrZ,30,40,31,39\n"
            + "\"  left,one  \",\" chrZ \",10,20,10,20\nmid,chrZ,20,30,22,28\n");
        Path dest = temp.resolve("results");
        String[] args = {"group-targets","--amplicons",csv.toString(),"--reference-index",fai.toString(),"--out",dest.toString()};
        assertEquals(0,run(args));
        var groups = Files.readAllLines(dest.resolve("amplicon_groups.tsv"));
        assertEquals(List.of("left,one\tchrZ\t10\t20\t10\t20\t1","mid\tchrZ\t20\t30\t22\t28\t2",
            "right\tchrZ\t30\t40\t31\t39\t3","separate\tchrA\t100\t200\t101\t199\t1"),groups.subList(1,5));
        assertEquals(List.of("chrZ\t9\t20\tleft,one","chrA\t99\t200\tseparate"),Files.readAllLines(dest.resolve("amplicons.1.bed")));
        assertEquals("chrZ\t21\t28\tmid\n",Files.readString(dest.resolve("targets.2.bed")));
        assertEquals(2,run(args));
        assertEquals(groups, Files.readAllLines(dest.resolve("amplicon_groups.tsv")));
    }

    @Test void randomizedPanelsMatchLiteralClosedIntervalCountingAndCyclicAssignment() throws Exception {
        Path fai = Files.writeString(temp.resolve("a.fai"),"A\t100000\t0\t60\t61\n");
        Random rng = new Random(735716L);
        record Region(String id,int start,int end) {}
        for (int trial = 0; trial < 24; trial++) {
            List<Region> regions = new ArrayList<>();
            for (int i=0;i<40;i++) regions.add(new Region("r"+i,10*i+1,10*i+1+rng.nextInt(137)));
            StringBuilder tsv = new StringBuilder(HEAD);
            var shuffled = new ArrayList<>(regions);
            Collections.shuffle(shuffled,rng);
            for (Region r : shuffled) tsv.append(r.id()).append("\tA\t").append(r.start()).append('\t')
                .append(r.end()).append('\t').append(r.start()).append('\t').append(r.end()).append('\n');
            Path panel = Files.writeString(temp.resolve("panel"+trial+".tsv"),tsv);
            Path dest = Files.createDirectory(temp.resolve("trial"+trial));
            var metrics = AmpliconSeqPanel.group(panel,fai,dest);
            int originalMax = regions.stream().mapToInt(a -> (int) regions.stream()
                .filter(b -> a.start() <= b.end() && b.start() <= a.end()).count()).max().orElseThrow();
            assertEquals(originalMax,metrics.get("groups"));
            var output = Files.readAllLines(dest.resolve("amplicon_groups.tsv"));
            for (int i=0;i<regions.size();i++)
                assertEquals(Integer.toString(i%originalMax+1),output.get(i+1).split("\t")[6]);
        }
    }

    @Test void topLevelReportsUnavailableOriginalAndDescribesUnknownOperations() throws Exception {
        Path counts = Files.writeString(temp.resolve("pileup.tsv"),"ID\n");
        Path out = temp.resolve("original-skip");
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(3,JLinAlgCli.run(new String[]{"ampliconseq","fit-noise-original","--source",
                temp.resolve("absent-source").toString(),"--pileup-counts",counts.toString(),"--out",out.toString()},stream,stream));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("absent-source"));
            assertFalse(Files.exists(out.resolve("position-thresholds.tsv")));
            log.reset();
            assertEquals(2,JLinAlgCli.run(new String[]{"ampliconseq","unknown"},stream,stream));
            assertTrue(log.toString().contains("Unknown ampliconseq operation"));
        }
    }

    @Test void invalidCoordinatesFailAndAnUnavailableReferenceSkips() throws Exception {
        Path fai = Files.writeString(temp.resolve("ref.fai"),"A\t50\t0\t60\t61\n");
        Path tsv = Files.writeString(temp.resolve("input.tsv"),HEAD+"id\tA\t42\t51\t42\t49\n");
        Path fail = temp.resolve("fail");
        assertEquals(2,run("group-targets","--amplicons",tsv.toString(),"--reference-index",fai.toString(),"--out",fail.toString()));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("id"));
        assertFalse(Files.exists(fail.resolve("amplicon_groups.tsv")));
        Path skipped = temp.resolve("skipped");
        assertEquals(3,run("group-targets","--amplicons",tsv.toString(),"--reference-index",temp.resolve("absent.fai").toString(),"--out",skipped.toString()));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("absent.fai"));
        assertFalse(Files.exists(skipped.resolve("amplicon_groups.tsv")));
    }
}
