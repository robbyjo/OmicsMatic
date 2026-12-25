/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.DriverManager;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.genetics.PredictDb;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PredixcanPhiTest {
    private static final String COLUMNS = "gene\tphi\tintercept\tslope\tslope_se\tmean_chi\tchi_se\tsettings\treplicates";
    private static final String GRID = "sample_size\th2\tUP\tDOWN\tDIP\n"
            + "100\t0\t2\t7\t4\n200\t0.05\t3\t3\t1\n100\t0.2\t7\t2\t3\n";
    private static final String JOB = "G1.1\tAbsent\n3\t2\n3\t2\n3\t2\n";
    private static final double EPS = 1e-12;

    @TempDir Path dir;

    private Path run(String name, int expected, String... options) throws Exception {
        Path output = dir.resolve(name);
        var args = new ArrayList<>(List.of("estimate-phi"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out", output.toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int code = PredixcanCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, () -> name + "\n" + log.toString(UTF_8));
        }
        assertFalse(Files.exists(output.resolve("work")), name);
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker), () -> name + "\n" + log.toString(UTF_8));
            if (Files.exists(output)) assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(marker), name);
            for (String product : List.of("phi.tsv", "matches.tsv", "settings.tsv", "model.db",
                    "model.db-wal", "model.db-shm", "model.db-journal"))
                assertFalse(Files.exists(output.resolve(product)), name + " " + product);
        }
        return output;
    }

    private Path job(String name, int expected, Path table, String... options) throws Exception {
        var args = new ArrayList<>(List.of("--method", "job", "--sample-size", "100", "--h2", "0.5",
                "--chi-table", table.toString()));
        args.addAll(List.of(options));
        return run(name, expected, args.toArray(String[]::new));
    }

    private Path gzip(String name, String data) throws Exception {
        Path file = dir.resolve(name + ".tsv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(data.getBytes(UTF_8));
        }
        return file;
    }

    private static Map<String, Map<String, String>> results(Path output) throws Exception {
        var lines = Files.readAllLines(output.resolve("phi.tsv"));
        assertEquals(COLUMNS, lines.get(0));
        String[] keys = COLUMNS.split("\t");
        var rows = new HashMap<String, Map<String, String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] values = line.split("\t", -1);
            assertEquals(keys.length, values.length, line);
            var row = new HashMap<String, String>();
            for (int i = 0; i < keys.length; i++) row.put(keys[i], values[i]);
            assertNull(rows.put(values[0], row), line);
        }
        return rows;
    }

    private static void check(Map<String, String> row, String field, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(field)), EPS, row.get("gene") + " " + field);
    }

    @Test void gzipJobKeepsLiteralGeneIdsAndAddsTwiceTheStandardErrorBeforeClipping() throws Exception {
        Path table = gzip("replicates", "GENE_1\tGENE_2\n1\t0.4\n3\t0.4\n5\t0.4\n");
        Path output = job("job", 0, table);
        var rows = results(output);
        assertEquals(Set.of("GENE_1", "GENE_2"), rows.keySet());
        String warning = Files.readString(output.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.contains("underscore") && warning.contains("literal"), warning);
        var first = rows.get("GENE_1");
        double se = 2 / Math.sqrt(3 - 1);
        check(first, "replicates", 3);
        check(first, "mean_chi", 3);
        check(first, "chi_se", se);
        check(first, "phi", (3 - 1 + 2 * se) / 50);
        check(rows.get("GENE_2"), "chi_se", 0);
        check(rows.get("GENE_2"), "phi", 0);
        assertFalse(Files.exists(output.resolve("model.db")));
    }

    private static void checkGrid(Path output, String replicates) throws Exception {
        var rows = results(output);
        assertEquals(Set.of("UP", "DOWN", "DIP"), rows.keySet());
        // x = N*h2 = (0,10,20). For UP and DOWN, RSS = 1.5, Sxx = 200 and residual df = 1.
        double se = Math.sqrt(1.5 / 200);
        var up = rows.get("UP");
        check(up, "settings", 3);
        assertEquals(replicates, up.get("replicates"));
        check(up, "intercept", 1.5);
        check(up, "slope", 0.25);
        check(up, "slope_se", se);
        check(up, "phi", 0.25 + se);
        var down = rows.get("DOWN");
        check(down, "intercept", 6.5);
        check(down, "slope", -0.25);
        check(down, "slope_se", se);
        check(down, "phi", 0);
        // A negative slope can still produce a positive estimate after adding its SE.
        check(rows.get("DIP"), "slope", -0.05);
        check(rows.get("DIP"), "phi", -0.05 + Math.sqrt(1.0 / 48));
    }

    @Test void zeroHeritabilityControlAndReplicateFilesGiveTheSameFreeInterceptFit() throws Exception {
        Path means = Files.writeString(dir.resolve("means.tsv"), GRID);
        checkGrid(run("means", 0, "--method", "grid", "--grid", means.toString()), "NA");
        String header = "UP\tDOWN\tDIP\n";
        // Unequal replicate counts must not change the weight of a setting in the fit.
        Path a = gzip("first", header + "1\t8\t3\n3\t6\t5\n");
        Path b = gzip("second", header + "4\t2\t0.5\n3\t3\t1\n2\t4\t1.5\n");
        Path c = gzip("third", header + "6\t1\t2\n7\t2\t3\n8\t3\t4\n");
        String manifest = "sample_size\th2\tpath\n100\t0\t" + a.getFileName() + "\n200\t0.05\t"
                + b.getFileName() + "\n100\t0.2\t" + c.getFileName() + "\n";
        Path files = Files.writeString(dir.resolve("files.tsv"), manifest);
        checkGrid(run("files", 0, "--method", "grid", "--grid-files", files.toString()), "8");
        run("both", 2, "--method", "grid", "--grid", means.toString(), "--grid-files", files.toString());
        Files.writeString(files, manifest.replace("third.tsv.gz", "first.tsv.gz"));
        run("reused", 2, "--method", "grid", "--grid-files", files.toString());
        Files.writeString(files, manifest);
        gzip("third", "DOWN\tUP\tDIP\n1\t6\t2\n2\t7\t3\n3\t8\t4\n");
        run("reordered", 2, "--method", "grid", "--grid-files", files.toString());
    }

    @Test void invalidJobSettingsAndMalformedReplicatesFailWithoutEstimates() throws Exception {
        Path table = Files.writeString(dir.resolve("job.tsv"), JOB);
        for (String[] pair : List.of(new String[]{"0", "0.5"}, new String[]{"10.5", "0.2"},
                new String[]{"100", "0"}, new String[]{"100", "-0.1"}, new String[]{"100", "1.1"},
                new String[]{"100", "NaN"})) {
            run("invalid-" + pair[0] + "-" + pair[1], 2, "--method", "job", "--sample-size", pair[0],
                    "--h2", pair[1], "--chi-table", table.toString());
        }
        int n = 0;
        for (String bad : List.of("G\tG\n1\t2\n3\t4\n", "G\n1\n", "G\n1\nNaN\n", "G\n1\nInfinity\n",
                "G\n1\n-0.01\n", "G\n1\nbad\n", "A\tB\n1\t2\n3\n")) {
            job("malformed-" + n++, 2, Files.writeString(table, bad));
        }
    }

    @Test void invalidGridKeysGenesValuesAndUnidentifiableFitsFailWithoutEstimates() throws Exception {
        int n = 0;
        for (String bad : List.of(GRID + "200\t0.050\t6\t6\t6\n", GRID.replace("DOWN", "UP"),
                GRID.replace("0.05", "-0.1"), GRID.replace("0.05", "1.1"), GRID.replace("200\t", "0\t"),
                GRID.replace("3\t3\t1", "3\tInf\t1"), GRID.replace("3\t3\t1", "3\t3"),
                "sample_size\th2\tG\n100\t0.1\t1\n100\t0.2\t2\n",
                "sample_size\th2\tG\n100\t0.4\t1\n200\t0.2\t3\n400\t0.1\t2\n")) {
            Path file = Files.writeString(dir.resolve("bad.tsv"), bad);
            run("invalid-grid-" + n++, 2, "--method", "grid", "--grid", file.toString());
        }
    }

    @Test void absentPrerequisitesSkipAndLeaveNoPartialResults() throws Exception {
        Path missing = dir.resolve("missing.tsv");
        job("missing-table", 3, missing);
        run("missing-grid", 3, "--method", "grid", "--grid", missing.toString());
        Path table = Files.writeString(dir.resolve("replicates.tsv"), JOB);
        job("missing-model", 3, table, "--model", dir.resolve("missing.db").toString());
        Path files = Files.writeString(dir.resolve("files.tsv"), "sample_size\th2\tpath\n"
                + "100\t0\t" + table + "\n100\t0.1\t" + missing + "\n100\t0.2\t" + table + "\n");
        run("missing-replicates", 3, "--method", "grid", "--grid-files", files.toString());
    }

    private Path model(boolean keepPhi) throws Exception {
        Path file = dir.resolve("source.db");
        try (var in = getClass().getResourceAsStream("/org/jlinalg/genetics/metaxcan/workflow/inputs/models/TissueA.db")) {
            assertNotNull(in);
            Files.copy(in, file);
        }
        Class.forName("org.sqlite.JDBC");
        try (var db = DriverManager.getConnection("jdbc:sqlite:" + file);
             var sql = db.createStatement()) {
            if (!keepPhi) sql.execute("ALTER TABLE extra DROP COLUMN phi");
            sql.execute("ALTER TABLE weights ADD COLUMN varID TEXT");
            sql.execute("UPDATE weights SET varID = rsid");
        }
        return file;
    }

    @Test void partialMatchWarnsAndAnUnrelatedTableSkipsWithoutRewritingTheSource() throws Exception {
        Path source = model(false);
        byte[] original = Files.readAllBytes(source);
        Path table = Files.writeString(dir.resolve("job.tsv"), JOB);
        Path partial = job("partial", 0, table, "--model", source.toString());
        String warning = Files.readString(partial.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.contains("partial") && warning.contains("matches.tsv"), warning);
        var matches = Files.readAllLines(partial.resolve("matches.tsv"));
        assertEquals(4, matches.size());
        assertEquals(Set.of("gene\tstatus", "G1.1\tmatched", "G2.2\tmodel_only", "Absent\testimate_only"),
                Set.copyOf(matches));
        var limits = new PredictDb.Limits(1048576, 100, 100, 60);
        var updated = PredictDb.read(partial.resolve("model.db"), limits, () -> {});
        assertEquals(PredictDb.read(source, limits, () -> {}).weights(), updated.weights());
        assertEquals(Set.of("G1.1"), updated.extra().keySet());
        assertEquals(0.04, updated.extra().get("G1.1").phi(), EPS);
        job("disjoint", 3, Files.writeString(table, JOB.replace("G1.1", "Other")), "--model", source.toString());
        assertArrayEquals(original, Files.readAllBytes(source));
    }

    @Test void alreadyAnnotatedModelCannotBeOverwritten() throws Exception {
        Path source = model(true);
        byte[] original = Files.readAllBytes(source);
        Path table = Files.writeString(dir.resolve("job.tsv"), JOB);
        job("previous", 2, table, "--model", source.toString());
        assertArrayEquals(original, Files.readAllBytes(source));
    }

    @Test void liveSqliteSidecarsPreventCopyAndRemainUntouched() throws Exception {
        Path source = model(false);
        byte[] original = Files.readAllBytes(source);
        Path table = Files.writeString(dir.resolve("job.tsv"), JOB);
        for (String suffix : List.of("-wal", "-shm", "-journal")) {
            Path sidecar = Files.writeString(Path.of(source + suffix), "active");
            job("live" + suffix, 2, table, "--model", source.toString());
            assertEquals("active", Files.readString(sidecar));
            Files.delete(sidecar);
        }
        assertArrayEquals(original, Files.readAllBytes(source));
    }
}
