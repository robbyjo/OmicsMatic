/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class RsqliteCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, RsqliteCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private Path create(int status, int count, String records) throws Exception {
        Path model = Files.writeString(dir.resolve("extra.tsv"),
                "gene\tgenename\tgene_type\tnetwork\tmodule\talpha\tlambda_min_mse\tn_snps_in_window\tn.snps.in.model\tpred.perf.R2\tpred.perf.pval\tpred.perf.qval\n"
                + "G\tName\tprotein_coding\tN\tM\t0.5\t0.1\t4\t"+count+"\t0.2\t0.01\tNA\n");
        Path weights = Files.writeString(dir.resolve("weights.tsv"),
                "gene\trsid\tvarID\tref_allele\teff_allele\tweight\tnetwork\n" + records);
        return check(status,"module","--extra",model.toString(),"--weights",weights.toString());
    }

    private static final String ROW = "G\trs1\tv1\tA\tG\t-0.25\tN\n";

    @Test void preservesAllelesAndNullAndDropsZero() throws Exception {
        var out = create(0,1,ROW + "G\trs2\tv2\tC\tT\t0\tN\n");
        try (var c = java.sql.DriverManager.getConnection("jdbc:sqlite:" + out.resolve("model.db"));
             var s = c.createStatement();
             var r = s.executeQuery("SELECT weight,eff_allele,\"pred.perf.qval\" FROM weights JOIN extra USING(gene)")) {
            assertTrue(r.next());
            assertEquals(-0.25,r.getDouble(1));
            assertEquals("G",r.getString(2));
            assertNull(r.getObject(3));
            assertFalse(r.next());
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero weights"));
    }

    @Test void duplicate() throws Exception { assertFalse(Files.exists(create(2,2,ROW+ROW).resolve("model.db"))); }
    @Test void mismatchedNetwork() throws Exception { create(2,1,ROW.replace("\tN","\tS")); }
    @Test void missingWeight() throws Exception { create(2,2,ROW); }
    @Test void missingFile() throws Exception { check(3,"module","--extra",dir.resolve("lost").toString()); }
}
