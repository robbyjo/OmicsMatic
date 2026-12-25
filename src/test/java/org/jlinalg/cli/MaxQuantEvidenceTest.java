/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantEvidenceTest {
    @TempDir Path dir;
    private static final String HEADER = "id\tPeptide ID\tMS/MS IDs\tType\t"
            + String.join("\t", MaxQuantRollup.NAMES) + "\n";
    private static final String PEPTIDES = "id\tProtein group IDs\tUnique (Groups)\tEvidence IDs\n"
            + "1\t3\tyes\t9;8\n2\t3;4\tno\t11\n5\t4\tyes\t12\n";
    private static final String GROUPS = "id\tProtein IDs\tReverse\tPotential contaminant\tOnly identified by site"
            + "\tPeptide IDs\tPeptide is razor\tUnique peptides\tRazor + unique peptides\n"
            + "3\tg1\t\t\t\t1;2\tTrue;False\t1\t1\n4\tg2\t\t\t\t2;5\tTrue;True\t1\t2\n";

    private static String row(String fields, int raw) {
        return fields + ("\t" + (double)raw).repeat(10) + ("\t" + raw * 2.0).repeat(10)
                + (raw > 0 ? "\t1" : "\t0").repeat(10) + "\n";
    }

    private static String features() {
        return HEADER + row("8\t1\t1;2\tMULTI-MSMS", 7)
                + row("9\t1\t\tMULTI-MATCH-MSMS", 5)
                + row("11\t2\t4\tMULTI-MATCH-MSMS", 8)
                + row("12\t5\t\tMULTI-MATCH", 4);
    }

    private Path execute(int expected, String selection, String policy, String evidence) throws IOException {
        Path output = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("aggregate", "--peptides-used", selection,
                "--peptides", Files.writeString(dir.resolve("peptides"), PEPTIDES).toString(),
                "--groups", Files.writeString(dir.resolve("groups"), GROUPS).toString(),
                "--out", output.toString()));
        if (policy != null) args.addAll(List.of("--evidence-policy", policy));
        if (evidence != null) args.addAll(List.of("--evidence", evidence.equals("absent")
                ? dir.resolve("absent").toString() : Files.writeString(dir.resolve("evidence"), evidence).toString()));
        var transcript = new ByteArrayOutputStream();
        try (var stream = new PrintStream(transcript)) {
            assertEquals(expected, MaxQuantTmtCli.run(args.toArray(String[]::new), stream, stream), transcript::toString);
        }
        if (expected != 0) {
            assertTrue(transcript.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            for (String name : List.of("evidence-types", "group-evidence", "peptides", "protein-groups", "assignments"))
                assertFalse(Files.exists(output.resolve(name + ".tsv")));
        }
        return output;
    }

    private static List<String> rows(Path output, String name) throws IOException {
        return Files.readAllLines(output.resolve(name + ".tsv"));
    }

    @Test void defaultPreservesEverySignalAndLinkedUsesIdsOnly() throws IOException {
        var implicit = execute(0, "unique", null, features());
        var all = execute(0, "unique", "all", features());
        var linked = execute(0, "unique", "linked", features());
        for (String file : List.of("peptides","protein-groups","assignments","group-evidence","evidence-types","summary"))
            assertEquals(rows(implicit, file), rows(all, file));
        var full = rows(all, "protein-groups");
        var direct = rows(linked, "protein-groups");
        assertTrue(full.get(1).endsWith("\t12.0".repeat(10) + "\t24.0".repeat(10) + "\t2".repeat(10)));
        assertTrue(direct.get(1).endsWith(row("", 7).stripTrailing()));
        assertTrue(direct.get(2).endsWith(row("", 0).stripTrailing()));
        assertTrue(direct.get(2).startsWith("4\tg2\t\t\t\t1\t2\t1\t"));
        assertTrue(rows(linked, "summary").contains("groups_with_only_unlinked_signal\t1"));
        assertTrue(rows(linked, "summary").contains("linked_spectra\t3"));
        assertTrue(Files.readString(linked.resolve("WARNINGS.md")).contains("Linked-only sensitivity"));
        assertTrue(Files.readString(all.resolve("WARNINGS.md")).contains("Preserved 2"));
        var types = rows(linked, "evidence-types");
        assertEquals(5, types.size());
        assertTrue(types.contains(row("MULTI-MATCH-MSMS\ttrue\ttrue\t1\t1", 8).stripTrailing()));
        assertTrue(types.contains(row("MULTI-MATCH-MSMS\tfalse\tfalse\t1\t1", 5).stripTrailing()));
    }

    @Test void reportsIncludeOnlySelectedPeptidesOnce() throws IOException {
        var linked = execute(0, "razor", "linked", features());
        var groups = rows(linked, "group-evidence");
        assertEquals(5, groups.size());
        assertEquals(row("3\ttrue\ttrue\t1\t1", 7).stripTrailing(), groups.get(1));
        assertEquals(row("3\tfalse\tfalse\t1\t1", 5).stripTrailing(), groups.get(2));
        assertEquals(row("4\ttrue\ttrue\t1\t1", 8).stripTrailing(), groups.get(3));
        assertEquals(row("4\tfalse\tfalse\t1\t1", 4).stripTrailing(), groups.get(4));
        assertTrue(rows(linked, "protein-groups").get(2).endsWith(row("", 8).stripTrailing()));
        assertTrue(rows(linked, "summary").contains("groups_with_only_unlinked_signal\t0"));
    }

    @Test void excludedRowsStillRequireValidLinksAndMeasurements() throws IOException {
        execute(2, "unique", "linked", features().replace("9\t1\t\t", "9\t2\t\t"));
        execute(2, "unique", "linked", features().replace("12\t5\t\tMULTI-MATCH", "12\t5\t\tUNMATCHED"));
        execute(2, "unique", "linked", features().replace("MULTI-MATCH\t4.0", "MULTI-MATCH\tNaN"));
        execute(2, "unique", "linked", features() + row("13\t5\t\tMULTI-MATCH", 0));
    }

    @Test void policyNeedsValidEvidenceAndExplicitValue() throws IOException {
        execute(2, "unique", "linked", null);
        execute(2, "unique", "linked-only", features());
        execute(3, "unique", "linked", "absent");
    }

    @Test void noLinkedSignalYieldsNoResultWithExcludedRowsVisible() throws IOException {
        var zero = execute(0, "unique", "linked", features().replace(row("8\t1\t1;2\tMULTI-MSMS", 7),
                row("8\t1\t1;2\tMULTI-MSMS", 0)));
        assertTrue(Files.readString(zero.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(rows(zero, "summary").contains("groups_with_signal\t0"));
        assertTrue(rows(zero, "summary").contains("groups_with_only_unlinked_signal\t2"));
    }
}
