/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantFigureTest {
    @TempDir Path dir;
    private static final String PLOT = "Name\tlogp1\tlogFC1\n";
    // Channel medians are log2(16). Channels 3,5,7 shift by +1,+2,+3 or their negatives.
    private static final String HIGH = "16\t16\t32\t16\t64\t16\t128\t16\t16\t16";
    private static final String MID  = "16\t16\t16\t16\t16\t16\t16\t16\t16\t16";
    private static final String LOW  = "16\t16\t8\t16\t4\t16\t2\t16\t16\t16";
    // For |t| = sqrt(12), df=4, the two-sided tail is 1 - 9*sqrt(3)/16.
    private static final double LOGP = -Math.log10(1 - 9*Math.sqrt(3)/16);

    private static String group(int id, String gene, String header, String values) {
        return id + "\tP" + id + "\t" + gene + "\t" + header + "\t\t\t\t1\t2\t" + values + "\n";
    }

    private static String group(int id, String gene, String values) {
        return group(id,gene,"sp|P" + id + "|MOCK Mock protein",values);
    }

    private Map<Integer,Map<String,String>> run(int code, String groups, String points, String... extra) throws IOException {
        Path tmp = Files.createTempDirectory(dir,"case-");
        Path input = tmp.resolve("proteinGroups.txt"), plot = tmp.resolve("plot.tsv"), out = tmp.resolve("result");
        var header = new StringBuilder("id\tProtein IDs\tGene names\tFasta headers\tReverse\tPotential contaminant"
                + "\tOnly identified by site\tUnique peptides\tRazor + unique peptides");
        for (int i=1; i<=10; i++) header.append("\tReporter intensity corrected ").append(i);
        Files.writeString(input,header + "\n" + groups);
        if (points != null) Files.writeString(plot,PLOT + points);
        var args = new ArrayList<>(List.of("figure","--groups",input.toString(),"--figure",plot.toString(),
                "--out",out.toString()));
        args.addAll(List.of(extra));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages,true,UTF_8)) {
            assertEquals(code,MaxQuantTmtCli.run(args.toArray(String[]::new),stream,stream),messages::toString);
        }
        Path result = out.resolve("figure.tsv");
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertFalse(Files.exists(out.resolve("run")));
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(messages.toString().contains(marker),messages::toString);
            assertTrue(warnings.contains(marker),warnings);
            assertFalse(Files.exists(result));
            assertFalse(Files.exists(out.resolve("summary.tsv")));
            return Map.of();
        }
        assertTrue(warnings.contains("Licensed search skipped"),warnings);
        var rows = new TreeMap<Integer,Map<String,String>>();
        try (var table = new MaxQuantTable(result)) {
            while (table.next()) {
                var row = new HashMap<String,String>();
                for (String key : List.of("match","group_id","gene_names","first_gn","effect","logp",
                        "effect_status","logp_status","candidates")) row.put(key,table.get(key));
                assertNull(rows.put(table.id("figure_row"),row));
            }
        }
        assertEquals(points.lines().count(),rows.size());
        return rows;
    }

    @Test void uniqueNamesRemainPairedAcrossEffectAndLogpDisagreements() throws IOException {
        String groups = group(1,"A",HIGH) + group(2,"B",MID) + group(3,"C",LOW);
        String points = "C\t1.58\t-2\nA\t1.59\t2.01\nB\t0\t0\n";
        var rows = run(0,groups,points);
        assertEquals("3",rows.get(2).get("group_id"));
        assertEquals("PASS",rows.get(2).get("effect_status"));
        assertEquals("FAIL",rows.get(2).get("logp_status"));
        var high = rows.get(3);
        assertEquals("UNIQUE_NAME",high.get("match"));
        assertEquals("1",high.get("group_id"));
        assertEquals(2,Double.parseDouble(high.get("effect")),1e-12);
        assertEquals(LOGP,Double.parseDouble(high.get("logp")),1e-10);
        assertEquals("FAIL",high.get("effect_status"));
        assertEquals("PASS",high.get("logp_status"));
        assertEquals("NA",rows.get(4).get("logp_status"));
        var relaxed = run(0,groups,points,"--effect-tolerance","0.02","--logp-tolerance","0.01");
        assertEquals("PASS",relaxed.get(2).get("logp_status"));
        assertEquals("PASS",relaxed.get(3).get("effect_status"));
    }

    @Test void panelFiltersPrecedeNameMultiplicityAndMedianCentering() throws IOException {
        var groups = new StringBuilder(group(1,"A",HIGH) + group(2,"B",MID) + group(3,"C",LOW));
        for (int col=4; col<=7; col++) {
            String[] fields = group(10+col,"A",HIGH).split("\t",-1);
            fields[col] = col == 7 ? "0" : "+";
            groups.append(String.join("\t",fields));
        }
        groups.append(group(30,"A",HIGH.replaceFirst("16","0")));
        var r = run(0,groups.toString(),"A\t1.59\t2\nB\t0\t0\nC\t1.59\t-2\n").get(2);
        assertEquals("UNIQUE_NAME",r.get("match"));
        assertEquals("1",r.get("group_id"));
        assertEquals(2,Double.parseDouble(r.get("effect")),1e-12);
    }

    @Test void repeatedLiteralNamesUseReciprocalEffectsInFigureOrder() throws IOException {
        String groups = group(7,"R",HIGH) + group(8,"B",MID) + group(9,"R",LOW);
        var rows = run(0,groups,"R\t0.01\t-2\nR\t0.02\t2\nB\t0\t0\n");
        assertEquals("9",rows.get(2).get("group_id"));
        assertEquals("7",rows.get(3).get("group_id"));
        for (int i : List.of(2,3)) {
            assertEquals("REPEATED_NAME",rows.get(i).get("match"));
            assertEquals("FAIL",rows.get(i).get("logp_status"));
        }
    }

    @Test void firstAccessionGnPreservesExportedLabelsAndBlankNamesStayNumerical() throws IOException {
        String groups = group(1,"OLD","sp|P1|X Example GN=NEW PE=1",HIGH)
                + group(2,"","sp|P2|Y Example GN=ALT",MID) + group(3,"",LOW);
        var rows = run(0,groups,"ALT\t0\t0\n\t1.59\t-2\nNEW\t1.59\t2\n");
        assertEquals("FIRST_GN",rows.get(2).get("match"));
        assertEquals("",rows.get(2).get("gene_names"));
        assertEquals("NUMERIC_ONLY",rows.get(3).get("match"));
        assertEquals("",rows.get(3).get("gene_names"));
        assertEquals("FIRST_GN",rows.get(4).get("match"));
        assertEquals("OLD",rows.get(4).get("gene_names"));
        assertEquals("NEW",rows.get(4).get("first_gn"));
    }

    @Test void matchingNeverFoldsCaseOrSplitsMultiGeneNames() throws IOException {
        String groups = group(1,"ABC",HIGH) + group(2,"X",MID) + group(3,"M;N",LOW);
        var rows = run(0,groups,"abc\t1.59\t2\nM\t1.59\t-2\nX\t0\t0\n");
        for (int i : List.of(2,3)) {
            assertEquals("UNMATCHED",rows.get(i).get("match"));
            assertEquals("",rows.get(i).get("group_id"));
        }
    }

    @Test void pValuesAndInputOrderCannotResolveTiedEffects() throws IOException {
        // Both R groups have effect 2. The second has |t| = sqrt(3) and -log10(P) about 0.80.
        String a = group(1,"R",HIGH), b = group(2,"R","16\t16\t16\t16\t64\t16\t256\t16\t16\t16");
        String rest = group(3,"M",MID) + group(4,"L",LOW) + group(5,"K",LOW);
        for (String prefix : List.of(a+b,b+a)) {
            var rows = run(0,prefix+rest,"R\t1.59\t2\nR\t0.80\t2\nM\t0\t0\nL\t1.59\t-2\nK\t1.59\t-2\n");
            for (int i : List.of(2,3)) {
                assertEquals("AMBIGUOUS",rows.get(i).get("match"));
                assertEquals("",rows.get(i).get("group_id"));
            }
        }
    }

    @Test void missingAndMalformedInputsNeverLeavePartialComparisons() throws IOException {
        String groups = group(1,"A",HIGH) + group(2,"B",MID) + group(3,"C",LOW);
        run(3,groups,null);
        run(2,groups,"A\t1.59\t2\nB\t0\t0\nC\t1.59\tNaN\n");
        run(2,groups,"A\t1.59\t2\nB\t0\t0\nC\tbad\t-2\n");
        run(2,groups + group(1,"D",HIGH),"A\t1.59\t2\nB\t0\t0\nC\t1.59\t-2\n");
    }
}
