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

class SusieConditionListTest {
    @TempDir Path temp;

    private static final String CONDITIONAL = "set_id\tvariant_id\tconditional_pip\n";
    private static final String WORKER = "set_index\tset_id\teffect_index\tvariant_index\tvariant_id\talpha\n";
    private static final String EFFECTS = "effect_index\tvariant_id\talpha\tin_credible_set\n";

    private Path table(String text) throws IOException {
        return Files.writeString(Files.createTempFile(temp,"susie-",".tsv"),text);
    }

    private Path run(int expected, String format, Path input, String... extra) throws IOException {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("condition-list","--format",format,"--input",input.toString(),
                "--out",out.toString(),"--no-config","--no-log"));
        args.addAll(Arrays.asList(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected,SusieWorkflowCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected != 0) {
            String status = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(status),log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(status));
            assertFalse(Files.exists(out.resolve("leads.tsv")));
            assertFalse(Files.exists(out.resolve("condition-list.txt")));
        }
        return out;
    }

    private static List<Map<String,String>> leads(Path out) throws IOException {
        try (var rows = PhmTables.open(out.resolve("leads.tsv"))) {
            return rows.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static String list(Path out) throws IOException {
        return Files.readString(out.resolve("condition-list.txt"));
    }

    @Test void ranksWithinEachSetByConditionalNotMarginalPip() throws IOException {
        var input = table("set_id\tvariant_id\tconditional_pip\tpip\n"
                + "locusA_L1\tx\t0.20\t0.99\nlocusB_L1\ty\t.99\t.98\nlocusA_L1\tz\t.75\t.8\n");
        var out = run(0,"conditional",input);
        assertEquals("z\ny\n",list(out));
        var rows = leads(out);
        assertEquals(List.of("locusA_L1","locusB_L1"),rows.stream().map(r -> r.get("set_id")).toList());
        assertEquals("0.75",rows.get(0).get("conditional_pip"));
        assertEquals("2",rows.get(0).get("members"));
        assertEquals("3",rows.get(0).get("source_record"));
        run(2,"conditional",table("set_id\tvariant_id\tpip\nL1\tx\t.9\n"));
    }

    @Test void overlappingSetsShareOneConditionIndexButRetainEveryLead() throws IOException {
        Path out = run(0,"conditional",table(CONDITIONAL + "A\ta\t.7\nB\tb\t1\nC\ta\t.9\n"));
        assertEquals("a\nb\n",list(out));
        var rows = leads(out);
        assertEquals(3,rows.size());
        assertEquals(List.of("1","2","1"),rows.stream().map(r -> r.get("condition_index")).toList());
        assertEquals("false",rows.get(0).get("duplicate_lead"));
        assertEquals("true",rows.get(2).get("duplicate_lead"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("duplicate_lead"));
    }

    @Test void maximumTiesRequireAnExplicitPolicyAndUseInputOrder() throws IOException {
        var input = table(CONDITIONAL + "L1\tz\t.5\nL1\ta\t.5\n");
        run(2,"conditional",input);
        run(2,"conditional",input,"--ties","error");
        run(2,"conditional",input,"--ties","last");
        Path out = run(0,"conditional",input,"--ties","first");
        assertEquals("z\n",list(out));
        assertEquals("2",leads(out).get(0).get("tied_maxima"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--ties first"));
        var earlier = table(CONDITIONAL + "L1\ta\t.1\nL1\tb\t.1\nL1\tc\t.8\n");
        assertEquals("c\n",list(run(0,"conditional",earlier)));
    }

    @Test void workerKeepsSetEffectAndExactVariantIdentities() throws IOException {
        String content = WORKER + "1\tL4\t4\t1\t a \t.1\n1\tL4\t4\t2\ta\t.9\n"
                + "2\tL2\t2\t2\ta\t.25\n2\tL2\t2\t3\tλ\t.75\n";
        Path file = temp.resolve("credible-sets.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write(content.getBytes(StandardCharsets.UTF_8));
        }
        Path out = run(0,"worker",file);
        assertEquals("a\nλ\n",list(out));
        var rows = leads(out);
        assertEquals("L4",rows.get(0).get("set_id"));
        assertEquals("4",rows.get(0).get("effect_index"));
        assertEquals("2",rows.get(1).get("effect_index"));
    }

    @Test void workerRejectsContradictorySetAndVariantAssignments() throws IOException {
        String prefix = WORKER + "1\tL1\t1\t1\ta\t.6\n";
        for (String row : List.of("1\tL2\t2\t2\tb\t.4","2\tL1\t1\t2\tb\t.4",
                "2\tL2\t1\t2\tb\t.4","1\tL1\t2\t2\tb\t.4",
                "2\tL2\t2\t1\tb\t.4","2\tL2\t2\t2\ta\t.4","2\tL2\t2\t0\tb\t.4"))
            run(2,"worker",table(prefix + row + "\n"));
    }

    @Test void nativeEffectsRespectMembershipAndNonconsecutiveEffectIndices() throws IOException {
        var input = table(EFFECTS + "2\tv1\t.02\ttrue\n2\tv2\t.98\tfalse\n"
                + "7\tv1\t.4\ttrue\n7\tv2\t.6\ttrue\n");
        Path out = run(0,"effects",input);
        assertEquals("v1\nv2\n",list(out));
        var rows = leads(out);
        assertEquals("2",rows.get(0).get("set_id"));
        assertEquals("7",rows.get(1).get("effect_index"));
        assertEquals("1",rows.get(0).get("members"));
        run(2,"effects",table(EFFECTS+"1\tv1\t1\tfalse\n"));
        run(2,"effects",table(EFFECTS+"1\tv1\t1\tTRUE\n"));
        run(2,"effects",table(EFFECTS+"1\tv1\t1\ttrue\n2\tv2\tNA\tfalse\n"));
    }

    @Test void selectedWhitespaceIsNeverTrimmedOrReplacedWithARunnerUp() throws IOException {
        for (String id : List.of(" a ","a b","a\u00a0b","a\u2002b","\ufeffa","a\u0001b")) {
            var input = table(CONDITIONAL + "A\tgood\t1\nB\t" + id + "\t.9\nB\tvalid\t.1\n");
            run(2,"conditional",input);
        }
    }

    @Test void invalidProbabilityMassOrLateRecordLeavesNoPartialList() throws IOException {
        run(2,"conditional",table(CONDITIONAL));
        for (String probability : List.of("0","-1","1.1","NaN","Infinity","1e-450","NA"," .1"))
            run(2,"conditional",table(CONDITIONAL+"A\ta\t1\nB\tb\t"+probability+"\n"));
        run(2,"conditional",table(CONDITIONAL+"A\ta\t.6\nA\tb\t.5\n"));
        run(2,"conditional",table(CONDITIONAL+"A\ta\t.6\nA\ta\t.4\n"));
        run(2,"conditional",table(CONDITIONAL+"A\ta\t.6\nB\tb\n"));
        run(2,"conditional",table(CONDITIONAL+"A\ta\t.6\nB\tb\t.9\textra\n"));
    }

    @Test void missingInputGivesActionableSkip() throws IOException {
        run(3,"worker",temp.resolve("unavailable.tsv"));
    }
}
