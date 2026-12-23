/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SnfCliTest {
    @TempDir Path dir;
    private Path inputs;
    private static final String HEADER = "view\tmetric\tmatrix\n";
    private static final String SCORES = "scores\tsqeuclidean\tscores.tsv\n";
    private static final String MARKS = "marks\tjaccard\tbinary.tsv\n";
    private static final String DISTANCES = "scores\tprecomputed\tsquared.tsv\n";
    private static final List<String> IDS = List.of("a","b","c","d","e","f","g","h");
    private static final int[] X = {0,2,5,9,31,34,38,43};
    private static final int[] Y = {1,3,2,5,28,35,34,36};
    private static final String[] BITS = {"1110000","1100000","1010100","1110100",
                                          "0000111","0000011","0001110","0000110"};

    @BeforeEach void writeViews() throws IOException {
        inputs = Files.createDirectory(dir.resolve("input tables"));
        var scores = new StringBuilder("obs_id\tx\ty\n");
        var all = new StringBuilder("obs_id\tx\tlow\ty\n");
        var binary = new StringBuilder("obs_id\tp\tq\tr\ts\tt\tu\tv\n");
        var squared = new StringBuilder("obs_id\t" + String.join("\t",IDS) + "\n");
        for (int i = 0; i < IDS.size(); i++) {
            String id = IDS.get(i);
            scores.append(id).append('\t').append(X[i]).append('\t').append(Y[i]).append('\n');
            all.append(id).append('\t').append(X[i]).append('\t').append(i%2).append('\t').append(Y[i]).append('\n');
            binary.append(id);
            for (char bit : BITS[i].toCharArray()) binary.append('\t').append(bit);
            binary.append('\n');
            squared.append(id);
            for (int j = 0; j < IDS.size(); j++) {
                int dx = X[i] - X[j], dy = Y[i] - Y[j];
                squared.append('\t').append(dx*dx + dy*dy);
            }
            squared.append('\n');
        }
        Files.writeString(inputs.resolve("scores.tsv"), scores);
        Files.writeString(inputs.resolve("all.tsv"), all);
        Files.writeString(inputs.resolve("binary.tsv"), binary);
        Files.writeString(inputs.resolve("squared.tsv"), squared);
    }

    private Path run(int expected, String name, String views, String... options) throws IOException {
        Path manifest = Files.writeString(inputs.resolve(name+".tsv"), HEADER + views);
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method","snf","--views",manifest.toString(),"--out",out.toString()));
        if (options.length == 0) args.addAll(List.of("--k","3","--sigma","0.3","--iterations","3"));
        else args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var printer = new PrintStream(log)) {
            assertEquals(expected, SnfCli.run(args.toArray(String[]::new),printer,printer), log::toString);
        }
        if (expected != 0) {
            assertFalse(log.toString().isBlank(), name);
            if (Files.exists(out)) {
                try (var paths = Files.walk(out)) {
                    assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")), name);
                }
            }
        }
        return out;
    }

    private static double[][] square(Path file, String heading, List<String> labels) throws IOException {
        List<String> lines = Files.readAllLines(file);
        assertEquals(heading + "\t" + String.join("\t",labels), lines.get(0));
        assertEquals(labels.size()+1, lines.size());
        double[][] data = new double[labels.size()][labels.size()];
        for (int i = 0; i < labels.size(); i++) {
            String[] row = lines.get(i+1).split("\t",-1);
            assertEquals(labels.size()+1, row.length);
            assertEquals(labels.get(i), row[0]);
            for (int j = 0; j < labels.size(); j++) {
                data[i][j] = Double.parseDouble(row[j+1]);
                assertTrue(Double.isFinite(data[i][j]) && data[i][j] >= 0);
                if (j < i) assertEquals(data[j][i], data[i][j], 1e-12);
            }
        }
        return data;
    }

    @Test void labeledFusionDistancesAndConcordanceFeedNativeUmap() throws IOException {
        Path out = run(0,"analysis",SCORES+MARKS);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","").contains("\"exit_code\":0"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        double[][] fusion = square(out.resolve("fusion.tsv"),"obs_id",IDS);
        Path distances = out.resolve("distances.tsv");
        double[][] d = square(distances,"obs_id",IDS);
        for (int i = 0; i < IDS.size(); i++) {
            for (int j = 0; j < IDS.size(); j++)
                assertEquals(i == j ? 0 : .5 - fusion[i][j], d[i][j], 1e-12);
        }
        assertTrue(d[0][1] < d[0][7]);
        var nmi = square(out.resolve("concordance.tsv"),"view",List.of("scores","marks","fused"));
        for (int i = 0; i < nmi.length; i++) {
            assertEquals(1, nmi[i][i], 1e-8);
            for (double x : nmi[i]) assertTrue(x <= 1 + 1e-8);
        }
        Path layout = dir.resolve("coordinates");
        var log = new ByteArrayOutputStream();
        try (var printer = new PrintStream(log)) {
            assertEquals(0, UmapNative.run(new String[]{"--method","umap","--engine","java",
                    "--metric","precomputed","--matrix",distances.toString(),"--out",layout.toString(),
                    "--neighbors","3","--init","random","--epochs","20"},printer,printer), log::toString);
        }
        var rows = Files.readAllLines(layout.resolve("results.tsv"));
        assertEquals("obs_id\tUMAP1\tUMAP2",rows.get(0));
        assertEquals(IDS.size()+1,rows.size());
        for (int i = 0; i < IDS.size(); i++) {
            String[] fields = rows.get(i+1).split("\t",-1);
            assertEquals(IDS.get(i),fields[0]);
            for (int j = 1; j <= 2; j++) assertTrue(Double.isFinite(Double.parseDouble(fields[j])));
        }
    }

    @Test void suppliedSquaredDistancesAndTopVarianceFeaturesMatchDirectFit() throws IOException {
        Path scores = run(0,"direct",SCORES+MARKS);
        Path matrix = run(0,"dist",DISTANCES+MARKS,"--engine","java","--k","3","--sigma","0.3","--iterations","3");
        // ceil(0.40 * 3) retains both x and y and discards the low-variance middle column.
        Path selected = run(0,"variable","scores\tvariance40\tall.tsv\n"+MARKS);
        for (String table : List.of("fusion.tsv","distances.tsv")) {
            var ref = square(scores.resolve(table),"obs_id",IDS);
            for (Path run : List.of(matrix, selected)) {
                var actual = square(run.resolve(table),"obs_id",IDS);
                for (int i = 0; i < IDS.size(); i++) assertArrayEquals(ref[i],actual[i],1e-12);
            }
        }
    }

    @Test void rejectMissingViewsDuplicateNamesAndRepeatedSources() throws IOException {
        run(2,"single",SCORES);
        run(2,"duplicate",SCORES+MARKS.replace("marks","scores"));
        for (String name : List.of("fused", "obs_id", "view"))
            run(2,"reserved-"+name,SCORES+MARKS.replace("marks",name));
        run(2,"same-file",SCORES+"other\tsqeuclidean\t./scores.tsv\n");
        run(2,"unknown",SCORES+MARKS.replace("jaccard","similarity"));
    }

    @Test void matchingNamesInDifferentRowOrderMustNotBePaired() throws IOException {
        Path file = inputs.resolve("binary.tsv");
        var lines = Files.readAllLines(file);
        java.util.Collections.swap(lines,1,2);
        Files.write(file,lines);
        run(2,"order",SCORES+MARKS);
    }

    @Test void rejectFractionalJaccardAndTwoEmptySets() throws IOException {
        Path file = inputs.resolve("binary.tsv");
        var lines = Files.readAllLines(file);
        lines.set(1,"a\t1\t1\t0\t0\t0.5\t0\t0");
        Files.write(file,lines);
        run(2,"fractional",SCORES+MARKS);
        lines.set(1,"a\t0\t0\t0\t0\t0\t0\t0");
        lines.set(2,"b\t0\t0\t0\t0\t0\t0\t0");
        Files.write(file,lines);
        run(2,"empty-sets",SCORES+MARKS);
    }

    @Test void rejectNegativeAsymmetricAndMislabeledDistanceMatrices() throws IOException {
        Path file = inputs.resolve("squared.tsv");
        var lines = Files.readAllLines(file);
        String[] first = lines.get(1).split("\t"), second = lines.get(2).split("\t");
        first[2] = "-1";
        second[1] = "-1";
        lines.set(1,String.join("\t",first));
        lines.set(2,String.join("\t",second));
        Files.write(file,lines);
        run(2,"negative",DISTANCES+MARKS);
        first[2] = "8";
        second[1] = "9";
        lines.set(1,String.join("\t",first));
        lines.set(2,String.join("\t",second));
        Files.write(file,lines);
        run(2,"asymmetric",DISTANCES+MARKS);
        second[1] = "8";
        lines.set(2,String.join("\t",second));
        lines.set(0,lines.get(0).replace("\ta\tb\t","\tb\ta\t"));
        Files.write(file,lines);
        run(2,"axis-order",DISTANCES+MARKS);
    }

    @Test void rejectMalformedControlsWithoutPublishingTables() throws IOException {
        int index = 0;
        for (String[] controls : List.of(new String[]{"--k","1"}, new String[]{"--k","8"},
                new String[]{"--k","2","--sigma","0"}, new String[]{"--k","2","--sigma","NaN"},
                new String[]{"--k","2","--iterations","-1"}, new String[]{"--k","2","--iterations","2.5"}))
            run(2,"invalid"+(++index),SCORES+MARKS,controls);
    }

    @Test void unavailableSecondViewSkipsAndLeavesNoPartialAnalysis() throws IOException {
        Path out = run(3,"missing",SCORES+"marks\tjaccard\tabsent-view.tsv\n");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","").contains("\"exit_code\":3"));
    }
}
