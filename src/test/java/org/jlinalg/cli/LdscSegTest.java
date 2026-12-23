/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscSegTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private Path file(String name) { return dir.resolve(name); }
    private static final String PLAN = "name\ttarget\tcontrols\nLiver\ta\tc\nKidney\tb\t-\n";
    private static final String COUNTS = "annotation\tM\trole\nbase\t50000\tbaseline\na\t1500\ttarget\n"
            + "c\t20000\tcontrol\nb\t2000\ttarget\n";

    private String prepare() throws IOException {
        Files.writeString(file("counts"), COUNTS);
        Files.writeString(file("tests"), PLAN);
        var s = new StringBuilder("SNP\tZ\tN\tweight_ld_score\tbase\ta\tc\tb\n");
        var r = new Random(21);
        for (int i = 0; i < 64; i++)
            s.append("rs").append(i).append('\t').append(i == 0 ? 4 : 0.6 + r.nextDouble())
                    .append('\t').append(9000 + 13*i).append('\t').append(1+i%5)
                    .append('\t').append(5+r.nextDouble()).append('\t').append(r.nextDouble())
                    .append('\t').append(1+r.nextDouble()).append('\t').append(r.nextDouble()).append('\n');
        Files.writeString(file("scores"), s);
        return s.toString();
    }

    private int run(String... extra) {
        List<String> args = new ArrayList<>(List.of("h2-cts", "--scores", file("scores").toString(),
                "--counts", file("counts").toString(), "--tests", file("tests").toString(),
                "--trait", "trait", "--family", "panel", "--out", file("out").toString(), "--blocks", "8"));
        args.addAll(List.of(extra));
        return LdscToolsCli.run(args.toArray(String[]::new), new PrintStream(log), new PrintStream(log));
    }

    private void rejected(int code, String... extra) throws IOException {
        assertEquals(code, run(extra), log::toString);
        assertTrue(log.toString().contains(code == 3 ? "SKIP3" : "FAIL2"), log::toString);
        assertTrue(Files.readString(file("out/WARNINGS.md")).contains("retry"));
        for (String name : List.of("cell_type_results.txt", "deletes.tsv", "annotations.tsv", "diagnostics.tsv"))
            assertFalse(Files.exists(file("out/" + name)));
    }

    @Test void conditionalPanelFeedsCompleteBonferroniFamily() throws Exception {
        prepare();
        assertEquals(0, run("--chisq-max","16"), log::toString);
        var results = Files.readAllLines(file("out/cell_type_results.txt"));
        assertEquals("Name\tCoefficient\tCoefficient_std_error\tCoefficient_P_value", results.get(0));
        assertEquals(3, results.size());
        assertTrue(Double.parseDouble(results.get(1).split("\t")[3]) <= Double.parseDouble(results.get(2).split("\t")[3]));
        assertTrue(Files.readString(file("out/diagnostics.tsv")).contains("Liver\ta\tc\t1\t64\t63\t16.0\t8"));
        assertEquals(17, Files.readAllLines(file("out/deletes.tsv")).size());
        assertTrue(Files.readString(file("out/manifest.yaml")).contains(FollowupSupport.hash(file("scores"))));
        assertTrue(log.toString().contains("200,000"));
        var stream = new PrintStream(log);
        assertEquals(0, LdscToolsCli.run(new String[]{"annotations","--input",file("out/annotations.tsv").toString(),
                "--test","coefficient","--correction","bonferroni","--out",file("adjusted").toString()}, stream, stream), log::toString);
        var adjusted = Files.readAllLines(file("adjusted/tests.tsv"));
        assertEquals(3, adjusted.size());
        for (String line : results.subList(1,3)) {
            String[] fields = line.split("\t");
            String row = adjusted.stream().filter(a -> a.contains("\t"+fields[0]+"\t")).findFirst().orElseThrow();
            assertEquals(Double.parseDouble(fields[3]), Double.parseDouble(row.split("\t")[8]), 1e-14);
        }
    }

    @Test void fixedInterceptAndDefaultCutoff() throws Exception {
        prepare();
        assertEquals(0, run("--intercept","1"), log::toString);
        assertTrue(Files.readString(file("out/diagnostics.tsv")).contains("\t64\t64\t80.0\t8\t1.0\t"));
    }

    @Test void compressedFileKeepsScoreOrder() throws Exception {
        prepare();
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file("s.gz")))) {
            Files.copy(file("scores"), gzip);
        }
        var p = LdscSegPanel.read(file("s.gz"), file("counts"), file("tests"));
        assertArrayEquals(new double[]{1500,20000,50000}, p.models().get(0).counts());
        assertArrayEquals(new double[]{2000,50000}, p.models().get(1).counts());
    }

    @Test void missingInputSkips() throws Exception { rejected(3); }
    @Test void singularSecondModelWithholdsBoth() throws Exception {
        String[] rows = prepare().split("\n");
        for (int i = 1; i < rows.length; i++) {
            String[] values = rows[i].split("\t");
            values[7] = values[4];
            rows[i] = String.join("\t",values);
        }
        Files.writeString(file("scores"), String.join("\n", rows));
        rejected(2);
        assertTrue(log.toString().contains("Kidney"), log::toString);
    }

    @Test void duplicateVariantFailsBeforeCutoff() throws Exception {
        Files.writeString(file("scores"), prepare().replace("rs0\t","rs1\t"));
        rejected(2, "--chisq-max","16");
        assertTrue(log.toString().contains("Duplicate SNP"));
    }

    @Test void rejectUnusedTarget() throws Exception {
        prepare();
        Files.writeString(file("tests"), PLAN.replace("Kidney\tb\t-\n",""));
        rejected(2);
        assertTrue(log.toString().contains("Unused target"));
    }

    @Test void rejectRepeatedControl() throws Exception {
        prepare();
        Files.writeString(file("tests"), PLAN.replace("\tc\n","\tc,c\n"));
        rejected(2);
    }

    @Test void rejectReorderedScores() throws Exception {
        Files.writeString(file("scores"),prepare().replace("base\ta","a\tbase"));
        rejected(2);
    }

    @Test void rejectWrongRole() throws Exception {
        prepare();
        Files.writeString(file("tests"),PLAN.replace("\tc\n","\tbase\n"));
        rejected(2);
    }

    @Test void rejectInvalidCount() throws Exception {
        prepare();
        Files.writeString(file("counts"),COUNTS.replace("1500","0"));
        rejected(2);
    }

    @Test void rejectInvalidIntercept() throws Exception {
        prepare();
        rejected(2,"--intercept","0");
    }

    @Test void helpIncludesRequiredActions() {
        assertEquals(0, run("--help"));
        String text = log.toString();
        assertTrue(text.contains("h2-cts") && text.contains("SKIP3") && text.contains("FAIL2"));
    }
}
