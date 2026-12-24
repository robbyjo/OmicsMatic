/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MsstatsCliTest {
    @TempDir Path tmp;
    final ByteArrayOutputStream terminal = new ByteArrayOutputStream();
    static final String H = "Protein\tRUN\tGROUP\tSUBJECT\tLogIntensities\n";
    static final String AB = "Label\tA\tB\nB-A\t-1\t1\n";

    Path file(String name, String value) throws Exception {
        Path f = tmp.resolve(name);
        if (name.endsWith(".gz")) {
            try (var zip = new GZIPOutputStream(Files.newOutputStream(f))) {
                zip.write(value.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(f,value);
        return f;
    }
    int run(String... options) {
        terminal.reset();
        var all = new ArrayList<>(List.of("msstats"));
        Collections.addAll(all,options);
        try (var p = new PrintStream(terminal,true,StandardCharsets.UTF_8)) {
            return JLinAlgCli.run(all.toArray(String[]::new),p,p);
        }
    }
    int fit(Path input, Path contrast, String dest) {
        return run("compare-native","--runs",input.toString(),"--contrasts",contrast.toString(),
                "--out",tmp.resolve(dest).toString());
    }

    @Test void checksBothGenuineSpikeinNormalizationsIncludingIntervalsAndFeatureFractions() throws Exception {
        Path source = Path.of("docs/literature/msstats");
        var runs = Files.readAllLines(source.resolve("SPIKEIN-RUNS.tsv"));
        var reference = Files.readAllLines(source.resolve("SPIKEIN-CONTRASTS.tsv"));
        StringBuilder contrasts = new StringBuilder("Label\tC1\tC2\tC3\tC4\tC5\tC6\n");
        for (int lo=1; lo<=6; lo++) for (int hi=lo+1; hi<=6; hi++) {
            contrasts.append("C").append(hi).append("-C").append(lo);
            for (int j=1; j<=6; j++) contrasts.append('\t').append(j == hi ? 1 : j == lo ? -1 : 0);
            contrasts.append('\n');
        }
        Path c = file("contrasts.tsv",contrasts.toString());
        for (String mode : List.of("none","equalizeMedians")) {
            var selected = new StringBuilder(runs.get(0)).append('\n');
            runs.stream().filter(line -> line.startsWith(mode+"\t")).forEach(line -> selected.append(line).append('\n'));
            assertEquals(0,fit(file(mode+".tsv.gz",selected.toString()),c,mode),terminal.toString());
            var result = Files.readAllLines(tmp.resolve(mode+"/results/comparisons.tsv"));
            assertEquals(MsstatsFixedEffects.HEADER,result.get(0));
            assertEquals(91,result.size());
            Map<String,String[]> byPair = new HashMap<>();
            for (String line : result.subList(1,result.size())) {
                var row = line.split("\t",-1);
                assertNull(byPair.put(row[0]+"/"+row[1],row));
            }
            int matched = 0;
            for (String line : reference) {
                String[] ref = line.split("\t",-1);
                if (!mode.equals(ref[0])) continue;
                String[] row = byPair.get(ref[1]+"/"+ref[2]);
                assertNotNull(row);
                assertEquals(ref[9],row[8]);
                for (int j : List.of(2,3,4,5,6,7,9,10,11,12)) {
                    int k = j + (j >= 11 ? 2 : 1);
                    assertEquals(Double.parseDouble(ref[k]),Double.parseDouble(row[j]),1e-10,mode+" "+ref[1]+" "+ref[2]+" "+j);
                }
                matched++;
            }
            assertEquals(90,matched);
        }
    }

    @Test void missingSidesPreserveSignedInfinityAndAdjustedZero() throws Exception {
        var runs = file("data.tsv",H+"p\t1\tA\ts\t1\np\t2\tA\ts\t2\np\t3\tB\ts\t3\np\t4\tB\ts\t4\n"
                +"q\t5\tC\ts\t7\nr\t1\tA\ts\tNA\nr\t2\tA\ts\t1\n");
        var c = file("contrast.tsv","Label\tC\tA\tB\nB-A\t0\t-1\t1\nA-C\t-1\t1\t0\n");
        assertEquals(0,fit(runs,c,"ok"));
        var lines = Files.readAllLines(tmp.resolve("ok/results/comparisons.tsv"));
        assertTrue(lines.stream().anyMatch(l -> l.startsWith("q\tB-A\tNA\tNA\tNA\tNA\tNA\tNA\tcompleteMissing")));
        assertTrue(lines.stream().anyMatch(l -> l.startsWith("q\tA-C\t-Inf\tNA\tNA\tNA\tNA\t0.0\toneConditionMissing")));
        assertTrue(lines.stream().anyMatch(l -> l.startsWith("p\tA-C\tInf\tNA\tNA\tNA\tNA\t0.0\toneConditionMissing")));
        assertTrue(terminal.toString().contains("Exclude these rows"));
    }

    @Test void preservesZeroTestDegreesOfFreedomInSaturatedPairedDesign() throws Exception {
        var r = file("runs.tsv",H+"p\t1\tA\tP1\t1\np\t2\tB\tP2\t3\np\t3\tB\tP1\t4\n");
        assertEquals(2,fit(r,file("contrast.tsv",AB),"invalid"));
        assertTrue(Files.readString(tmp.resolve("invalid/WARNINGS.md")).contains("noTestDF"));
        var fields=Files.readAllLines(tmp.resolve("invalid/results/comparisons.tsv")).get(1).split("\\t");
        assertEquals(0, Double.parseDouble(fields[5]));
        assertEquals("NA",fields[6]);
        assertEquals("NA",fields[7]);
    }

    @Test void independentBiologicalSubjectsUseOriginalFixedEffectsModel() throws Exception {
        var r = file("runs.tsv",H+"\"p\"\t1\tA\tP1\t1\n\"p\"\t2\tA\tP2\t3\n\"p\"\t3\tB\tP3\t4\n\"p\"\t4\tB\tP4\t6\n");
        assertEquals(0,fit(r,file("c.tsv",AB),"independent"));
        var row = Files.readAllLines(tmp.resolve("independent/results/comparisons.tsv")).get(1).split("\t");
        assertEquals("\"p\"",row[0]);
        assertEquals(3,Double.parseDouble(row[2]));
        assertEquals(Math.sqrt(2),Double.parseDouble(row[3]),1e-14);
        assertEquals(2,Double.parseDouble(row[5]));
        assertTrue(Files.readString(tmp.resolve("independent/manifest.yaml")).contains("one run per subject"));
    }

    @Test void preservesDiagnosticOutputForUnestimableResidualVariance() throws Exception {
        var r = file("runs.tsv",H+"p\t1\tA\ts\t1\np\t2\tB\ts\t3\n");
        assertEquals(2,fit(r,file("c.tsv",AB),"insufficient"));
        var output = Files.readString(tmp.resolve("insufficient/results/comparisons.tsv"));
        assertTrue(output.contains("p\tB-A\t2.0\tNA\tNA\t0.0\tNA"));
        assertTrue(Files.readString(tmp.resolve("insufficient/WARNINGS.md")).contains("UNREPORTABLE ANALYSIS"));
    }

    @Test void entirelyMissingProteinRetainsSourceMissingIdentifierAndIssue() throws Exception {
        var r = file("runs.tsv",H+"m\t1\tA\ts\tNA\nm\t2\tB\ts\tNA\n"
                +"p\t1\tA\ts\t1\np\t2\tB\ts\t5\np\t3\tA\ts\t2\np\t4\tB\ts\t7\n");
        assertEquals(0,fit(r,file("c.tsv",AB),"allmissing"));
        assertTrue(Files.readString(tmp.resolve("allmissing/results/comparisons.tsv"))
                .contains("NA\tB-A\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n"));
        assertTrue(terminal.toString().contains("no observed run intensity"));
    }

    @Test void rejectsDuplicateRunsAndMalformedContrastsAndKeepsAnExistingDirectory() throws Exception {
        var c = file("c.tsv",AB);
        var dup = file("dup.tsv",H+"p\t1\tA\ts\t0\np\t1\tA\ts\t1\np\t2\tB\ts\t3\n");
        assertEquals(2,fit(dup,c,"dup"));
        assertTrue(terminal.toString().contains("Duplicate Protein/RUN"));
        var good = file("good.tsv",H+"p\t1\tA\ts\t0\np\t2\tB\ts\t3\n");
        assertEquals(2,fit(good,file("bad.tsv","Label\tA\tB\nx\t1\t1\n"),"bad"));
        assertFalse(Files.exists(tmp.resolve("bad/results")));
        Files.createDirectory(tmp.resolve("existing"));
        file("existing/keep","valuable");
        assertEquals(2,fit(good,c,"existing"));
        assertEquals("valuable",Files.readString(tmp.resolve("existing/keep")));
    }

    @Test void missingInputsAndRRuntimeSkipWithAction() throws Exception {
        var c = file("c.tsv",AB);
        assertEquals(3,fit(tmp.resolve("absent"),c,"missing"));
        assertTrue(Files.readString(tmp.resolve("missing/WARNINGS.md")).contains("Supply a readable --runs"));
        var features = file("f.tsv","placeholder\n");
        assertEquals(3,run("dda","--features",features.toString(),"--contrasts",c.toString(),
                "--rscript",tmp.resolve("no-such-Rscript").toString(),"--out",tmp.resolve("runtime").toString()));
        assertTrue(Files.readString(tmp.resolve("runtime/WARNINGS.md")).contains("Install MSstats 4.8.7"));
        assertFalse(Files.exists(tmp.resolve("runtime/results")));
    }

    @Test void rejectsUnknownConditionClassBeforeLaunchingR() throws Exception {
        var f = file("features.tsv","placeholder\n");
        var c = file("contrasts.tsv",AB);
        assertEquals(2,run("dda","--features",f.toString(),"--contrasts",c.toString(),"--condition-class","integer",
                "--out",tmp.resolve("class").toString()));
        assertTrue(Files.readString(tmp.resolve("class/WARNINGS.md")).contains("character or factor"));
        assertFalse(Files.exists(tmp.resolve("class/results")));
    }
}
