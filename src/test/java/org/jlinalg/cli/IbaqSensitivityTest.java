/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class IbaqSensitivityTest {
    @TempDir Path dir;
    private static final String DESIGN = "sample\tgroup\nw1\tWT\nw2\tWT\nw3\tWT\na1\tA\na2\tA\na3\tA\n";
    private static final String HEADER = "Protein IDs\tw1\tw2\tw3\ta1\ta2\ta3\n";
    private static final String ROW = "P\t1\t2\t4\t8\t16\t32\n";
    private static final List<String> MODELS = List.of("filled_pooled","filled_welch","observed_pooled","observed_welch");

    private Path run(String mode, String data, String design, String ref, int expected) throws IOException {
        Path work = Files.createTempDirectory(dir,"case");
        Path input = work.resolve(mode.equals("p230") ? "mmc2.xlsx" : "values.tsv");
        if (data != null) Files.writeString(input,data);
        Path out = work.resolve("result");
        var args = new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",out.toString()));
        if (design != null) {
            Path layout = Files.writeString(work.resolve("design.tsv"),design);
            args.addAll(List.of("--design",layout.toString()));
        }
        if (ref != null) args.addAll(List.of("--reference",ref));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,ProteinGroupsCli.run(args.toArray(String[]::new),console,console),log.toString(UTF_8));
        }
        if (expected != 0) {
            String signal = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(signal),log.toString(UTF_8));
            // A rejected option may fail before a transaction is opened.
            if (mode.equals("tmt") && !Files.exists(out)) return out;
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(signal));
            try (var stream = Files.list(out)) {
                assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                        stream.map(p -> p.getFileName().toString()).sorted().toList());
            }
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        return out;
    }

    private static List<Map<String,String>> contrasts(Path out) throws IOException {
        var columns = new ArrayList<>(List.of("protein_id","group","reference","observed_group","observed_reference"));
        for (String model : MODELS)
            for (String field : List.of("difference","se","df","t","p","pass")) columns.add(model + "_" + field);
        columns.addAll(List.of("variance_changed","pooled_changed","welch_changed"));
        try (var reader = AnalysisFileSupport.open(out.resolve("contrasts.tsv"),columns.toArray(String[]::new))) {
            assertEquals(columns, reader.getHeaderNames());
            return reader.getRecords().stream().map(row -> row.toMap()).toList();
        }
    }

    private static double value(Map<String,String> row, String key) {
        return Double.parseDouble(row.get(key));
    }

    private static void flags(Map<String,String> row, boolean variance, boolean pooled, boolean welch) {
        assertEquals(Boolean.toString(variance),row.get("variance_changed"));
        assertEquals(Boolean.toString(pooled),row.get("pooled_changed"));
        assertEquals(Boolean.toString(welch),row.get("welch_changed"));
    }

    @Test void completeRowsRespectDesignGroupOrderAndSourceOrder() throws IOException {
        String design = "sample\tgroup\nz1\tZ\nw1\tWT\na1\tA\nw2\tWT\na2\tA\nz2\tZ\n";
        String matrix = "Protein IDs\tw1\tw2\ta1\ta2\tz1\tz2\n"
                + "Z;Q\t1\t2\t0.0625\t0.125\t16\t32\n"
                + "A\t2\t4\t0.125\t0.25\t32\t64\n";
        var rows = contrasts(run("ibaq",matrix,design,"WT",0));
        assertEquals(List.of("Z/Z;Q","Z/A","A/Z;Q","A/A"),
                rows.stream().map(r -> r.get("group") + "/" + r.get("protein_id")).toList());
        for (var r : rows) {
            assertEquals("WT",r.get("reference"));
            assertEquals("2",r.get("observed_group"));
            assertEquals("2",r.get("observed_reference"));
            double diff = r.get("group").equals("Z") ? 4 : -4;
            for (String m : MODELS) {
                assertEquals(diff,value(r,m+"_difference"),1e-12);
                assertEquals(Math.sqrt(.5),value(r,m+"_se"),1e-12);
                assertEquals(2,value(r,m+"_df"),1e-12);
                assertEquals(diff/Math.sqrt(.5),value(r,m+"_t"),1e-12);
                // Closed form for the two-sided t tail at df = 2.
                assertEquals(1 - Math.sqrt(32.0/34),value(r,m+"_p"),1e-12);
                assertEquals("true",r.get(m+"_pass"));
            }
            flags(r,false,false,false);
        }
    }

    @Test void missingValuesAreExcludedFromObservedArmAndMinDetFollowsTheRowFilter() throws IOException {
        String input = HEADER + "P\t1\t2\t4\t16\t32\t0\n"
                + "Q\t1\t2\tNA\t1\t2\t1\n"
                + "drop\t1\t0\t0\t4\t8\t0.0625\n";
        Path out = run("ibaq",input,DESIGN,"WT",0);
        var rows = contrasts(out);
        assertEquals(List.of("P","Q"),rows.stream().map(r -> r.get("protein_id")).toList());
        var p = rows.get(0);
        assertEquals("2",p.get("observed_group"));
        assertEquals("3",p.get("observed_reference"));
        assertEquals("3",rows.get(1).get("observed_group"));
        assertEquals("2",rows.get(1).get("observed_reference"));
        // log2(A) is [4,5] versus [0,1,2]. The retained donor for a3 has log2 intensity 0.
        assertEquals(3.5,value(p,"observed_pooled_difference"),1e-12);
        assertEquals(5.0/6,value(p,"observed_pooled_se"),1e-12);
        assertEquals(3,value(p,"observed_pooled_df"),1e-12);
        assertEquals(Math.sqrt(7.0/12),value(p,"observed_welch_se"),1e-12);
        assertEquals(49.0/17,value(p,"observed_welch_df"),1e-12);
        for (String variance : List.of("pooled","welch")) {
            assertEquals(2,value(p,"filled_"+variance+"_difference"),1e-12);
            assertEquals(Math.sqrt(8.0/3),value(p,"filled_"+variance+"_se"),1e-12);
            assertEquals("false",p.get("filled_"+variance+"_pass"));
            assertEquals("true",p.get("observed_"+variance+"_pass"));
        }
        flags(p,false,true,true);
        assertEquals(3,Files.readAllLines(out.resolve("imputed.tsv")).size());
        assertTrue(Files.readString(out.resolve("excluded.tsv")).contains("drop\tbelow_two_thirds"));
    }

    @Test void pooledDecisionCanChangeWhileWelchStaysNegative() throws IOException {
        // The filled triplicates [1,3,2] versus [0,0,0] give equal SE but df 4 versus 2.
        String data = HEADER + "P\t1\t1\t1\t2\t8\tNA\nQ\t1\t2\t4\t2\t8\t4\n";
        var r = contrasts(run("ibaq",data,DESIGN,"WT",0)).get(0);
        assertEquals(4,value(r,"filled_pooled_df"),1e-12);
        assertEquals(2,value(r,"filled_welch_df"),1e-12);
        assertEquals("true",r.get("filled_pooled_pass"));
        for (String model : List.of("filled_welch","observed_pooled","observed_welch"))
            assertEquals("false",r.get(model+"_pass"));
        flags(r,true,true,false);
    }

    @Test void smallSignificantDifferenceAndZeroVarianceDoNotPass() throws IOException {
        String data = HEADER + "small\t1\t1.01\t1.02\t1.2\t1.21\t1.22\nflat\t1\t1\t1\t8\t8\t8\n";
        var rows = contrasts(run("ibaq",data,DESIGN,"WT",0));
        for (String m : MODELS) {
            assertTrue(value(rows.get(0),m+"_p") < .05);
            assertEquals("false",rows.get(0).get(m+"_pass"));
            assertEquals(1,value(rows.get(1),m+"_p"),1e-12);
            assertEquals("false",rows.get(1).get(m+"_pass"));
        }
    }

    @Test void requireKnownReferenceAndAtLeastTwoGroupsWithReplicates() throws IOException {
        run("ibaq",HEADER+ROW,DESIGN,"absent",2);
        run("ibaq",HEADER+ROW,DESIGN.replace("\tA\n","\tWT\n"),"WT",2);
        run("ibaq",HEADER+ROW,DESIGN.replace("a2\tA\na3\tA\n",""),"WT",2);
        run("ibaq",HEADER+ROW,DESIGN.replace("w2\tWT\nw3\tWT\n",""),"WT",2);
    }

    @Test void missingSampleFailsOnlyWhenTestingIsRequested() throws IOException {
        String data = HEADER + "P\t1\t2\t4\t0\t16\t32\n";
        run("ibaq",data,DESIGN,"WT",2);
        Path out = run("ibaq",data,DESIGN,null,0);
        assertTrue(Files.readString(out.resolve("matrix.tsv")).contains("\tNA\t"));
        assertFalse(Files.exists(out.resolve("contrasts.tsv")));
    }

    @Test void tmtDoesNotAcceptIbaqReference() throws IOException {
        String data = "Protein IDs\tReverse\tPotential contaminant\tOnly identified by site\tUnique peptides\t"
                + "w1\tw2\tw3\ta1\ta2\ta3\nP\t\t\t\t2\t1\t2\t4\t8\t16\t32\n";
        run("tmt",data,DESIGN,"WT",2);
    }

    @Test void missingPublicWorkbookSkips() throws IOException {
        run("p230",null,null,null,3);
    }

    @Test void wrongPublicWorkbookFails() throws IOException {
        run("p230","not the released workbook",null,null,2);
    }
}
