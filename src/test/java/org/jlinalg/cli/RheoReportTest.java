/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class RheoReportTest {
    private static final String A = "00000001-0002-4003-8004-000000000005";
    private static final String P = "00000011-0012-4013-8014-000000000015";
    private static final String R = "00000021-0022-4023-8024-000000000025";
    private static final Map<String,String> REQUEST = Map.of("automation", A, "package", P, "version", "1", "run", R);

    private static Map<String,Object> snapshot() {
        return new HashMap<>(Map.of("id", R, "status", "FINISHED", "automation", Map.of("id", A),
                "package", Map.of("id", P, "automation", A, "version", "1")));
    }

    private static String row(Object run) {
        return RheoReport.reconcile(REQUEST, run, new ArrayList<>()).lines().skip(1).findFirst().orElseThrow();
    }

    @Test void compareInstantsBeforeTruncatingMilliseconds() {
        var run = snapshot();
        run.put("created_on", "2024-02-29T23:59:59.9994Z");
        run.put("start_time", "2024-03-01T05:30:00.0002+05:30");
        run.put("end_time", "2024-02-29T19:00:01.0011-05:00");
        assertEquals("1\tFINISHED\t0\t1000\tNA\tNA\tNA\tNA\tNA\tCHECK_SCHEMA", row(run));
        run.remove("start_time");
        assertTrue(row(run).startsWith("1\tFINISHED\tNA\tNA\t"));
        run.put("end_time", "2024-02-29T23:59:59.9993Z");
        assertThrows(IllegalArgumentException.class, () -> row(run));
        for (String x : List.of("private-date", "2025-02-29T00:00:00Z", "2025-04-01T00:00:00")) {
            run.put("end_time", x);
            var ex = assertThrows(IllegalArgumentException.class, () -> row(run));
            assertFalse(ex.getMessage().contains(x));
        }
    }

    @Test void distinguishMissingSchemaFromAnEmptyOne() {
        var run = snapshot();
        assertTrue(row(run).endsWith("CHECK_SCHEMA"));
        run.put("package", Map.of("id", P, "automation", A, "version", "1", "schema", Map.of("outputs", Map.of())));
        run.put("outputs", null);
        assertTrue(row(run).endsWith("0\t0\t0\t0\t0\tNO_OUTPUTS"));
        run.put("outputs", Map.of("extra", "value"));
        assertTrue(row(run).endsWith("0\t0\t0\t0\t1\tCHECK_OUTPUTS"));
    }

    @Test void countPresenceByKeyWithoutTreatingFalseOrEmptyAsNull() {
        var run = snapshot();
        var values = new HashMap<String,Object>(Map.of("a", false, "b", 0L, "c", "", "d", List.of()));
        var schema = Map.of("outputs", Map.of("a", Map.of(), "b", Map.of(), "c", Map.of(), "d", Map.of()));
        run.put("package", Map.of("id", P, "automation", A, "version", "1", "schema", schema));
        run.put("outputs", values);
        assertTrue(row(run).endsWith("4\t4\t0\t0\t0\tVERIFY"));
        values.put("b", null);
        values.remove("d");
        values.put("extra", null);
        assertTrue(row(run).endsWith("4\t2\t1\t1\t1\tCHECK_OUTPUTS"));
        run.put("status", "FAILED");
        assertTrue(row(run).endsWith("4\t2\t1\t1\t1\tSTOP"));
    }

    @Test void rejectUnboundOrAmbiguousSnapshots() {
        for (Object bad : List.of(List.of(), List.of(REQUEST, REQUEST), Map.of("run", R), Map.of("run", "x"),
                Map.of("run", R, "package", P, "version", "1", "automation", A, "name", "extra"))) {
            assertThrows(IllegalArgumentException.class, () -> RheoReport.reconcile(bad, snapshot(), new ArrayList<>()));
        }
        for (var entry : Map.of("id", A, "package", P, "automation", Map.of("id", P), "status", "MISSING",
                "outputs", List.of()).entrySet()) {
            var run = snapshot();
            run.put(entry.getKey(), entry.getValue());
            assertThrows(IllegalArgumentException.class, () -> row(run));
        }
        var run = snapshot();
        run.put("package", Map.of("id", P, "automation", A, "version", "1", "schema", Map.of("outputs", List.of())));
        assertThrows(IllegalArgumentException.class, () -> row(run));
    }

    @Test void unresolvedRunsAreNeverMarkedForUse() {
        for (String status : SevenBridgesRheo.STATES) {
            var run = snapshot();
            run.put("status", status);
            String review = switch (status) {
                case "FAILED", "ABORTED" -> "STOP";
                case "FINISHED" -> "CHECK_SCHEMA";
                default -> "WAIT";
            };
            assertEquals("1\t" + status + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t" + review, row(run));
        }
        assertEquals("1\tMISSING\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tMISSING", row(List.of()));
    }
}
