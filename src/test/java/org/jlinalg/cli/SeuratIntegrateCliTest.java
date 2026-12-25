/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SeuratIntegrateCliTest {
    @TempDir Path dir;
    private static final String REF = "cell g2 g1\nr2 5 3\nr1 3 4\nr3 1 2\n";
    private static final String QUERY = "cell g2 g1\n01 7 1\n1 1 8\nother 0 7\nend 3 3\n";
    private static final String SPACE = "cell PC1 PC2\n01 -1 2\n1 5 2\nother 0 2\nend 14 2\n";
    private static final String ANCHORS = "reference_cell query_cell score\nr2 1 0.5\nr3 end 1\nr1 01 1\n";
    private static final List<String> FILES = List.of("integrated.tsv", "corrections.tsv", "weights.tsv",
            "anchors.tsv", "neighbors.tsv", "weight-space.tsv");

    private String file(String text) throws IOException {
        return Files.writeString(Files.createTempFile(dir, "seurat input ", ".tsv"), text.replace(' ', '\t')).toString();
    }

    private List<String> options() throws IOException {
        return new ArrayList<>(List.of("seurat-groups", "integrate", "--reference", file(REF),
                "--query", file(QUERY), "--weight-space", file(SPACE), "--anchors", file(ANCHORS),
                "--k-weight", "2", "--no-config", "--no-log"));
    }

    private static void set(List<String> args, String flag, String value) {
        int index = args.indexOf(flag);
        if (index < 0) args.addAll(List.of(flag, value));
        else args.set(index + 1, value);
    }

    private Path run(List<String> args, int expected, String name) throws IOException {
        Path output = dir.resolve(name);
        boolean existed = Files.exists(output);
        set(args, "--out", output.toString());
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code),log::toString);
            if (existed) return output;
            for (String f : FILES) assertFalse(Files.exists(output.resolve(f)),f);
            String warning = Files.readString(output.resolve("WARNINGS.md"));
            assertTrue(warning.contains(code),warning);
            if (expected == 3) assertTrue(warning.contains("Restore"),warning);
        } else {
            for (String f : FILES) assertTrue(Files.isRegularFile(output.resolve(f)),f);
            assertFalse(Files.readString(output.resolve("WARNINGS.md")).isBlank());
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        return output;
    }

    private static void matrix(Path path, List<String> cells, double[][] expected) throws IOException {
        List<String> lines = Files.readAllLines(path);
        assertEquals("cell\tg2\tg1",lines.get(0));
        assertEquals(cells.size()+1,lines.size());
        for (int i=0; i<cells.size(); i++) {
            String[] row = lines.get(i+1).split("\t",-1);
            assertEquals(cells.get(i),row[0]);
            assertEquals(3,row.length);
            for (int g=0; g<2; g++) assertEquals(expected[i][g],Double.parseDouble(row[g+1]),1e-12,lines.get(i+1));
        }
    }

    @Test void preserveReferenceSubtractSignedDifferencesAndDoNotClip() throws IOException {
        Path out = run(options(),0,"ok");
        // k=2 gives zero weight at the radius. In PC space "other" is nearest
        // to 01, even though its expression is much closer to cell 1.
        matrix(out.resolve("corrections.tsv"),List.of("01","1","other","end"),
                new double[][]{{4,-3},{-4,5},{4,-3},{2,1}});
        matrix(out.resolve("integrated.tsv"),List.of("r2","r1","r3","01","1","other","end"),
                new double[][]{{5,3},{3,4},{1,2},{3,4},{5,3},{-4,10},{1,2}});
        var w = Files.readAllLines(out.resolve("weights.tsv"));
        assertEquals("cell\tanchor\tweight",w.get(0));
        assertEquals(5,w.size());
        assertTrue(w.get(3).startsWith("other\t3\t"),w.toString());
        assertEquals(1,Double.parseDouble(w.get(3).split("\t")[2]),1e-14);
    }

    @Test void threeAnchorKernelMatchesHandCalculationAndSavedSearchReplaysExactly() throws IOException {
        var args = options();
        set(args,"--k-weight","3");
        set(args,"--sd-weight","2");
        Path exact = run(args,0,"exact");
        double near = 1-Math.exp(-(1-1.0/14));
        double far = 1-Math.exp(-0.5*(1-5.0/14));
        double w = near/(near+far);
        String[] row = Files.readAllLines(exact.resolve("integrated.tsv")).get(6).split("\t");
        assertEquals("other",row[0]);
        assertEquals(-(4*w-4*(1-w)),Double.parseDouble(row[1]),1e-12);
        assertEquals(7-(-3*w+5*(1-w)),Double.parseDouble(row[2]),1e-12);
        for (String option : List.of("anchors","neighbors","weight-space"))
            set(args,"--"+option,exact.resolve(option+".tsv").toString());
        Path replay = run(args,0,"replayed");
        for (String f : FILES) assertEquals(-1,Files.mismatch(exact.resolve(f),replay.resolve(f)),f);
    }

    @Test void rejectWrongDistanceInsteadOfRecomputingRanks() throws IOException {
        var args = options();
        Path exact = run(args,0,"exact");
        var rows = Files.readAllLines(exact.resolve("neighbors.tsv"));
        String first = rows.get(1);
        rows.set(1,first.substring(0,first.lastIndexOf('\t')+1)+"0.75");
        set(args,"--neighbors",Files.write(dir.resolve("bad ranks.tsv"),rows,UTF_8).toString());
        run(args,2,"invalid");
    }

    @ParameterizedTest
    @ValueSource(strings = {"--reference","--query","--weight-space","--anchors","--neighbors"})
    void unavailableInputsPromptForRestoration(String key) throws IOException {
        var args = options();
        set(args,key,dir.resolve("missing.tsv").toString());
        run(args,3,"skip");
    }

    @Test void expressionColumnsAndCellOrdersAreContracts() throws IOException {
        var args = options();
        int n = 0;
        for (String bad : List.of(QUERY.replace("g2 g1","g1 g2"),QUERY.replace("01 7","r1 7"),
                QUERY.replace("other 0","1 0"),QUERY.replace("7 1","-7 1"),QUERY.replace("0 7","0 NaN"))) {
            set(args,"--query",file(bad));
            run(args,2,"query"+n++);
        }
        set(args,"--query",file(QUERY));
        set(args,"--reference",file(REF.replace("5 3","5 -3")));
        run(args,2,"bad-reference");
        set(args,"--reference",file(REF));
        for (String bad : List.of(SPACE.replace("01 -1 2\n1 5 2","1 5 2\n01 -1 2"),
                SPACE.replace("end 14 2\n",""),SPACE.replace("-1","Infinity"))) {
            set(args,"--weight-space",file(bad));
            run(args,2,"space"+n++);
        }
    }

    @Test void rejectAmbiguousOrUnresolvableAnchors() throws IOException {
        var args = options();
        int n = 0;
        for (String bad : List.of(ANCHORS+"r1 01 1\n",ANCHORS.replace("r2 1","absent 1"),
                ANCHORS.replace("end 1","absent 1"),ANCHORS.replace("0.5","1.5"))) {
            set(args,"--anchors",file(bad));
            run(args,2,"anchor"+n++);
        }
    }

    @Test void preserveExistingResults() throws IOException {
        var args = options();
        Path out = run(args,0,"keep");
        byte[] before = Files.readAllBytes(out.resolve("integrated.tsv"));
        set(args,"--sd-weight","2");
        run(args,2,"keep");
        assertArrayEquals(before,Files.readAllBytes(out.resolve("integrated.tsv")));
    }
}
