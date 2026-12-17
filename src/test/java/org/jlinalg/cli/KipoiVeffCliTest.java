/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class KipoiVeffCliTest {
    @TempDir Path dir;
    private static final String PAIRS = "id\tchannel\tref\talt\n";
    private static final String SCORES = "id\tchannel\tdiff\n";

    private String read(String name) throws Exception {
        return Files.readString(dir.resolve("out").resolve(name)).replace("\r\n","\n");
    }

    private void check(String input, int expected, String... basis) throws Exception {
        Path destination = dir.resolve("out"), source = dir.resolve("input.tsv.gz");
        if (input != null) {
            try (var f = new GZIPOutputStream(Files.newOutputStream(source))) {
                f.write(input.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        String op = basis.length == 0 ? "score" : "project";
        var args = new ArrayList<>(List.of(op,"--input",source.toString(),"--out",destination.toString()));
        if (basis.length > 0) {
            Path file = dir.resolve("basis.tsv");
            if (!basis[0].equals("missing")) Files.writeString(file,basis[0]);
            args.addAll(List.of("--basis", file.toString()));
        }
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected,KipoiVeffCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        assertEquals(expected == 0,Files.exists(destination.resolve("summary.tsv")));
        assertEquals(expected == 0,Files.exists(destination.resolve(op.equals("score") ? "scores.tsv" : "components.tsv")));
        if (expected != 0) {
            String tag = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(tag));
            assertTrue(read("WARNINGS.md").contains(tag));
        }
    }

    private static String axes() {
        var t = new StringBuilder("channel\tmean\tsd\tpc1\tpc2\tpc3\tpc4\tpc5\tpc6\n");
        for (int i = 1; i <= 919; i++) {
            t.append(i).append("\t1\t2");
            for (int k = 1; k <= 6; k++) t.append(k == i ? "\t1" : "\t0");
            t.append('\n');
        }
        return t.toString();
    }

    private static String block(String id) {
        var t = new StringBuilder();
        for (int i = 1; i <= 919; i++) t.append(id).append('\t').append(i).append('\t').append(i).append('\n');
        return t.toString();
    }

    @Test void signedDifferencesAndEffect() throws Exception {
        check(PAIRS+"x\t1\t0.25\t0.75\nx\t2\t0.75\t0.25\n",0);
        String[] rows = read("scores.tsv").split("\n");
        for (int i = 1; i <= 2; i++) {
            int sign = i == 1 ? 1 : -1;
            String[] fields = rows[i].split("\t");
            assertEquals(sign*0.5,Double.parseDouble(fields[4]));
            assertEquals(sign*Math.log(9),Double.parseDouble(fields[7]),1e-14);
            assertEquals(Math.log(3),Double.parseDouble(fields[8]),1e-14);
        }
    }

    @Test void sourceSingularities() throws Exception {
        check(PAIRS+"x\t1\t0\t1\nx\t2\t1\t1\nx\t3\t0\t0\nx\t4\t1\t0\n",0);
        String text = read("scores.tsv");
        assertTrue(text.contains("-Infinity\tInfinity\tInfinity\tInfinity"));
        assertTrue(text.contains("Infinity\t-Infinity\t-Infinity\tInfinity"));
        assertEquals(2,text.lines().filter(t -> t.endsWith("NaN\tNaN")).count());
        assertTrue(read("summary.tsv").contains("4\t0\t4\t4"));
        assertTrue(read("WARNINGS.md").contains("endpoints"));
    }

    @Test void unboundedScoresRetainDifference() throws Exception {
        check(PAIRS+"z\t919\t-1\t1.25\n",0);
        assertTrue(read("scores.tsv").contains("2.25\tNaN\tNaN\tNaN\tNaN"));
        assertTrue(read("WARNINGS.md").contains("outside"));
    }

    @Test void standardizeAndFill() throws Exception {
        check(SCORES+block("a")+block("b").replace("b\t1\t1\n","b\t1\tNA\n"),0,axes());
        assertTrue(read("components.tsv").contains("a\t0.0\t0.5\t1.0\t1.5\t2.0\t2.5\nb\t-0.5\t0.5"));
        assertTrue(read("WARNINGS.md").contains("filled with zero"));
        assertTrue(read("summary.tsv").contains("2\t919\t6\t1"));
    }

    @ParameterizedTest @ValueSource(strings={"0","-1","920","NA","2.5","01"})
    void badChannel(String c) throws Exception { check(PAIRS+"x\t"+c+"\t.1\t.2\n",2); }
    @ParameterizedTest @ValueSource(strings={"","NaN","-Infinity","NA","1e999"})
    void badScore(String c) throws Exception { check(PAIRS+"x\t1\t"+c+"\t.2\n",2); }
    @Test void absent() throws Exception { check(null,3); }
    @Test void absentAxes() throws Exception { check(SCORES+block("a"),3,"missing"); }
    @Test void duplicate() throws Exception { check(PAIRS+"x\t1\t.1\t.2\n".repeat(2),2); }
    @Test void noRows() throws Exception { check(PAIRS,2); }
    @Test void partial() throws Exception { check(SCORES+block("a")+"b\t1\t.1\n",2,axes()); }
    @Test void duplicateBlock() throws Exception { check(SCORES+block("a").repeat(2),2,axes()); }
    @Test void unordered() throws Exception { check(SCORES+"x\t2\t.1\n",2,axes()); }
    @Test void emptyAxes() throws Exception { check(SCORES+block("a"),2,axes().split("\n")[0]+"\n"); }
    @Test void invalidScale() throws Exception { check(SCORES+block("a"),2,axes().replaceFirst("1\t2\t","1\t0\t")); }
    @Test void badInputKey() throws Exception { check(PAIRS+"=1\t1\t.1\t.2\n",2); }
}
