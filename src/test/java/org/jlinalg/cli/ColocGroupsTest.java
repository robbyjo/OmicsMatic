/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ColocGroupsTest {
    @TempDir Path temp;
    private static final String PAIRS = "phenotype_1_id\tcs_idx1\tphenotype_2_id\tcs_idx2\tPP.H4\n";
    private static final String GWAS = "gwas_id\tgwas_cs_idx\tgwas_hit\tphenotype_id\tqtl_cs_idx\tPP.H4\n";
    private static final String SUSIE = "cluster_id\tqtl_type\tphenotype_id\tvariant_id\tcs_id\tpip\n";
    private static final String LINK = "A_e_G\t1\tA_pc1\t1.0\t0.8\n";
    private static final String HIT = "Study\t1.0\trs1\tA_pc1\t1\t0.9\n";
    private static final String GROUP = "A_e_G_cs_1-A_pc1_cs_1-gwas_Study_cluster_A_cs_1";

    private Path input(String text) throws IOException {
        return Files.writeString(Files.createTempFile(temp, "coloc-", ".tsv"), text);
    }

    private Path gzip(String text) throws IOException {
        Path path = Files.createTempFile(temp, "coloc-", ".tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
            stream.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    private Path run(int expected, Path pairs, Path gwas, String... extra) throws IOException {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("groups", "--tissue", "T", "--pairs", pairs.toString(),
                "--gwas", gwas.toString(), "--out", out.toString(), "--no-config", "--no-log"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            int code = ColocSignalsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, log::toString);
        }
        if (expected != 0) {
            String message = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(message), log::toString);
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(message), warnings);
            for (String name : List.of("groups.tsv","qtl-groups.tsv","summary.tsv","direct.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private Map<String,Map<String,String>> indexed(Path out, String filename, String key) throws IOException {
        var result = new HashMap<String,Map<String,String>>();
        try (var reader = PhmTables.open(out.resolve(filename), key)) {
            for (var row : reader) {
                assertTrue(row.isConsistent());
                assertNull(result.put(row.get(key), row.toMap()), "Duplicate " + row.get(key));
            }
        }
        return result;
    }

    private Map<String,Map<String,String>> groups(Path out) throws IOException {
        return indexed(out, "groups.tsv", "signal_id");
    }

    private static void counts(Map<String,String> row, int e, int both, int pc, int neither) {
        assertNotNull(row);
        assertEquals(e + both + pc + neither, Integer.parseInt(row.get("total")));
        assertEquals(e, Integer.parseInt(row.get("e_only")));
        assertEquals(both, Integer.parseInt(row.get("both")));
        assertEquals(pc, Integer.parseInt(row.get("pc_only")));
        assertEquals(neither, Integer.parseInt(row.get("neither")));
    }

    @Test void duplicateAndReverseEdgesFormOneComponentButDoNotCreateDirectLinks() throws IOException {
        Path pairs = gzip(PAIRS + LINK + "A_pc1\t1\tA_e_G\t1.0\t0.91\n" + LINK);
        Path gwas = gzip(GWAS + HIT + HIT + "Study\t1\trs1\tA_e_G\t1\t0.1\n");
        Path out = run(0, pairs, gwas);
        var graph = groups(out);
        assertEquals(Set.of(GROUP), graph.keySet());
        var row = graph.get(GROUP);
        assertEquals("T", row.get("tissue"));
        assertEquals("A", row.get("cluster_id"));
        for (String key : List.of("num_gwas_coloc","num_e_coloc","num_pc_coloc"))
            assertEquals("1", row.get(key));
        var summary = indexed(out,"summary.tsv","scope");
        assertEquals(Set.of("tissue_cluster_cs","variant","gwas_variant"), summary.keySet());
        for (var totals : summary.values()) counts(totals, 0, 0, 1, 0);
    }

    @Test void strictAndInclusiveCutoffsApplyToBothKindsOfEdge() throws IOException {
        Path pairs = input(PAIRS + "A_e_G\t1\tA_pc1\t1\t0.75\n");
        Path gwas = input(GWAS + HIT + "Study\t2\trs2\tA_e_G\t1\t0.75\n");
        Path strict = run(0, pairs, gwas);
        assertEquals(Set.of("A_pc1_cs_1-gwas_Study_cluster_A_cs_1"), groups(strict).keySet());
        counts(indexed(strict,"summary.tsv","scope").get("variant"), 0, 0, 1, 1);
        Path inclusive = run(0, pairs, gwas, "--inclusive","true");
        assertEquals(Set.of(GROUP + "-gwas_Study_cluster_A_cs_2"), groups(inclusive).keySet());
        counts(indexed(inclusive,"summary.tsv","scope").get("variant"), 1, 0, 1, 0);
        Path changed = run(0, pairs, gwas, "--h4","0.7");
        assertEquals(groups(inclusive), groups(changed));
    }

    @Test void directMaximaDistinguishVariantFromStudyAndClusterScope() throws IOException {
        Path pairs = input(PAIRS + LINK);
        Path gwas = input(GWAS + HIT
                + "Study\t1\trs1\tA_pc1\t1\t0.01\n"
                + "Other\t1\trs1\tA_e_G\t1\t0.8\n"
                + "Study\t1\trs1\tB_e_H\t1\t0.9\n"
                + "Study\t2\trs2\tA_e_G\t2\t0.5\n");
        Path out = run(0, pairs, gwas);
        var summary = indexed(out,"summary.tsv","scope");
        counts(summary.get("tissue_cluster_cs"), 2, 0, 1, 1);
        counts(summary.get("variant"), 0, 1, 0, 1);
        counts(summary.get("gwas_variant"), 1, 1, 0, 1);
        assertEquals(Set.of("A_e_G_cs_1-A_pc1_cs_1-gwas_Other_cluster_A_cs_1-gwas_Study_cluster_A_cs_1",
                "B_e_H_cs_1-gwas_Study_cluster_B_cs_1"), groups(out).keySet());
    }

    @Test void susieSingletonsAndFirstMaximumLeadsAreIndependentOfGwasMembership() throws IOException {
        Path pairs = input(PAIRS + LINK + "A_e_G\t2\tA_pc1\t1\t0.2\n");
        Path gwas = input(GWAS + HIT + "Study\t1\trs1\tA_e_G\t2\t0.81\n");
        Path susie = gzip(SUSIE
                + "A\teqtl\tA_e_G\trs9\t1\t0.5\n"
                + "A\teqtl\tA_e_G\trs2\t1\t0.5\n"
                + "A\tpcqtl\tA_pc1\trs2\t1\t0.2\n"
                + "A\tpcqtl\tA_pc1\trs4\t1\t0.8\n"
                + "A\teqtl\tA_e_G\trs3\t2\t1\n"
                + "A\tpcqtl\tA_pc2\trs5\t1\t1\n");
        Path out = run(0, pairs, gwas, "--susie",susie.toString());
        assertEquals(Set.of("A_e_G_cs_1-A_e_G_cs_2-A_pc1_cs_1-gwas_Study_cluster_A_cs_1"), groups(out).keySet());
        var qtl = indexed(out, "qtl-groups.tsv", "signal_id");
        String coupled = "A_e_G_cs_1-A_pc1_cs_1";
        assertEquals(Set.of(coupled,"A_e_G_cs_2","A_pc2_cs_1"), qtl.keySet());
        assertEquals("rs4;rs9", qtl.get(coupled).get("lead_var_set"));
        assertEquals("rs2;rs4;rs9", qtl.get(coupled).get("var_set"));
        assertEquals("rs3", qtl.get("A_e_G_cs_2").get("lead_var_set"));
        assertEquals("rs5", qtl.get("A_pc2_cs_1").get("var_set"));
        assertEquals("0", qtl.get("A_pc2_cs_1").get("num_e_coloc"));
        assertEquals("1", qtl.get("A_pc2_cs_1").get("num_pc_coloc"));
    }

    @Test void qtlOnlyComponentSurvivesWithoutAnyAcceptedGwasEdge() throws IOException {
        Path out = run(0, input(PAIRS + LINK), input(GWAS + "Study\t1\trs1\tA_pc1\t1\t0.1\n"));
        var graph = groups(out);
        assertEquals(Set.of("A_e_G_cs_1-A_pc1_cs_1"), graph.keySet());
        assertEquals("0", graph.values().iterator().next().get("num_gwas_coloc"));
        counts(indexed(out,"summary.tsv","scope").get("variant"), 0, 0, 0, 1);
    }

    @Test void invalidPosteriorOrMalformedLateRecordNeverPublishesPartialResults() throws IOException {
        Path pairs = input(PAIRS + LINK);
        for (String bad : List.of("NaN","Infinity","1.01","-0.01","NA"))
            run(2, pairs, input(GWAS + HIT + "Study\t2\trs2\tA_pc1\t1\t" + bad + "\n"));
        run(2, input(PAIRS + LINK + "A_pc1\t1\tA_e_G\t2\n"), input(GWAS + HIT));
    }

    @Test void fractionalIndicesAndCrossClusterEdgesAreRejected() throws IOException {
        Path gwas = input(GWAS + HIT);
        run(2, input(PAIRS + "A_e_G\t1.5\tA_pc1\t1\t0.9\n"), gwas);
        run(2, input(PAIRS + LINK), input(GWAS + "Study\t1.5\trs1\tA_pc1\t1\t0.9\n"));
        run(2, input(PAIRS + "A_e_G\t1\tB_pc1\t1\t0.8\n"), gwas);
    }

    @Test void missingInputsSkipWithoutPartialResults() throws IOException {
        Path absent = temp.resolve("absent.tsv");
        Path pairs = input(PAIRS + LINK), gwas = input(GWAS + HIT);
        run(3, absent, gwas);
        run(3, pairs, absent);
        run(3, pairs, gwas, "--susie",absent.toString());
    }
}
