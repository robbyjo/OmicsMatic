/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.mrpresso.MrPressoRandom;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class EwceNativeTest {
    @TempDir Path dir;
    private int run(String target, String... options) {
        var args = new ArrayList<>(List.of("enrich","--out",dir.resolve(target).toString()));
        args.addAll(List.of(options));
        try (var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return EwceCli.run(args.toArray(String[]::new),quiet,quiet);
        }
    }
    private String file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }
    @Test void adjustsAcrossListsWithinEachRegionAndRejectsPartialFamilies() throws Exception {
        String h="stage\tdataset\tregion\tcell_class\tcell_type\tfactor\tp\n";
        String base="adult\tA\tcortex\tglia\t", other="adult\tA\tstem\tglia\t";
        String content=h+base+"A\tF1\t0.01\n"+base+"A\tF2\t0.04\n"+base+"B\tF1\t0.032\n"+base+"B\tF2\t1.0\n"+other+"A\tF1\t0.01\n";
        try (var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            String[] args={"adjust-study","--input",file("raw",content),"--out",dir.resolve("adj").toString()};
            assertEquals(0,EwceNative.run(args,quiet,quiet));
            var rows=Files.readAllLines(dir.resolve("adj/adjusted.tsv"));
            assertEquals(base+"A\tF1\t0.04",rows.get(1));
            assertEquals(other+"A\tF1\t0.01",rows.get(5));
            assertTrue(Files.readString(dir.resolve("adj/families.tsv")).contains("cortex\t2\t2\t4"));
            args[2]=file("raw",content.replace(base+"B\tF2\t1.0\n",""));args[4]=dir.resolve("incomplete").toString();
            assertEquals(2,EwceNative.run(args,quiet,quiet));
            assertFalse(Files.exists(dir.resolve("incomplete/adjusted.tsv")));
        }
    }
    @Test void savedPermutationBufferMatchesFreshRSequenceIncludingFinalSingletonDraw() {
        for (int n : new int[]{1,2,7,128,153}) {
            for (int k : new int[]{0,1,n/2,n}) {
                var reused = new EwceSampler(1234,n,k);
                var reference = new MrPressoRandom(1234, MrPressoRandom.Sampling.REJECTION);
                int[] actual = new int[k];
                for (int r=0;r<20;r++) {
                    reused.draw(actual);
                    assertArrayEquals(reference.sampleWithoutReplacement(n,k),actual);
                }
            }
        }
    }
    @Test void replayDeduplicatesDrawGenesAndUsesInclusiveTailAndWithinLevelBh() throws Exception {
        String matrix = file("matrix.tsv","gene\tA\tB\tzero\na\t1\t0\t0\nb\t1\t0\t0\nc\t0\t1\t0\nd\t0\t1\t0\n");
        String hits = file("hits","b\na\na\nabsent\nexcluded\n"), bg=file("bg","d\nc\nb\na\nabsent\n");
        String draw = file("draw","a\tb\na\ta\nc\td\nc\ta\n");
        assertEquals(0,run("ok","--hits",hits,"--specificity",matrix,"--background",bg,"--min-genes","3",
                "--draws",draw,"--reps","4","--bootstrap-sums","true","--level","2"));
        var lines=Files.readAllLines(dir.resolve("ok/results.tsv"));
        assertEquals(4,lines.size());
        String[] a=lines.get(1).split("\t");
        assertArrayEquals(new String[]{"A","2","0.25"}, Arrays.copyOfRange(a,0,3));
        assertEquals(2.0,Double.parseDouble(a[3]));
        assertEquals(0.75,Double.parseDouble(a[5]));
        assertTrue(lines.contains("zero\t2\t1.0\tNaN\tNaN\t1.0"));
        assertEquals(List.of("replicate\tA\tB\tzero","1\t2.0\t0.0\t0.0","2\t1.0\t0.0\t0.0","3\t0.0\t2.0\t0.0","4\t1.0\t1.0\t0.0"),Files.readAllLines(dir.resolve("ok/bootstrap-sums.tsv")));
        assertTrue(Files.readString(dir.resolve("ok/hit-membership.tsv")).contains("absent\tabsent_from_specificity\nexcluded\tabsent_from_background"));
        assertTrue(Files.readString(dir.resolve("ok/WARNINGS.md")).contains("2 of 4"));
    }
    @Test void oneReplicateAndZeroExceedancesRetainUndefinedSampleSd() throws Exception {
        String matrix=file("m","gene\tA\tB\na\t1\t0\nb\t0\t1\n");
        assertEquals(0,run("one","--specificity",matrix,"--hits",file("h","a\n"),"--min-genes","1",
                "--draws",file("d","b\n"),"--reps","1"));
        assertTrue(Files.readAllLines(dir.resolve("one/results.tsv")).contains("A\t1\t0.0\tInf\tNaN\t0.0"));
    }
    @Test void skippedMissingInputAndFailedDrawPublishDiagnosticsWithoutPartialScience() throws Exception {
        String matrix=file("m","gene\tA\na\t1\nb\t0\n"), hits=file("h","a\n");
        assertEquals(3,run("missing","--specificity",matrix,"--hits",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Supply"));
        for (String bad : List.of("z\n","a\na\n","")) {
            String target="bad"+bad.length();
            assertEquals(2,run(target,"--specificity",matrix,"--hits",hits,"--reps","1","--min-genes","1",
                    "--draws",file("draw",bad),"--bootstrap-sums","true"));
            assertTrue(Files.readString(dir.resolve(target+"/analysis-status.json")).contains("failed"));
            assertFalse(Files.exists(dir.resolve(target+"/bootstrap-sums.tsv")));
        }
    }
}
