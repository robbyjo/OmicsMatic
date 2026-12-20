/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class SevenBridgesRheoTest {
    @TempDir Path dir;
    private static final String AUTOMATION = "ace00000-1111-4222-8333-444444444444";
    private static final String PACKAGE = "abc00000-1111-4222-8333-444444444444";
    private static final String RUN = "def00000-1111-4222-8333-444444444444";
    private static final String VERSION = "v1.2-pre_release+4";
    private static final String DIGEST = "0123456789abcdef".repeat(4);
    private static final String HEADER = "action\tautomation\tpackage\tversion\trun\tstatus\tstate_sha256\n";

    private static String response(String action, String run, String status, String digest) {
        return String.join("\t", action, AUTOMATION, PACKAGE, VERSION, run, status, digest);
    }

    private String accepted(String action, String row) throws IOException {
        var warnings = new ArrayList<String>();
        SevenBridgesRheo.write(action, row, dir, warnings);
        assertEquals(HEADER + row + "\n", Files.readString(dir.resolve("automation.tsv")));
        String text = String.join("\n", warnings);
        assertTrue(text.contains("API response only"));
        assertTrue(text.contains("Results and charges are unverified"));
        for (String value : List.of(AUTOMATION, PACKAGE, VERSION, RUN, DIGEST)) assertFalse(text.contains(value));
        return text;
    }

    private void reject(String action, String row) {
        var warnings = new ArrayList<String>();
        IOException error = assertThrows(IOException.class, () -> SevenBridgesRheo.write(action, row, dir, warnings));
        for (String value : List.of(AUTOMATION, PACKAGE, VERSION, RUN, DIGEST, "secret-value"))
            assertFalse(error.getMessage().contains(value));
        assertTrue(warnings.isEmpty());
        assertFalse(Files.exists(dir.resolve("automation.tsv")));
    }

    @Test void checkRequiresReadyAndNoRun() throws IOException {
        String action = "rheo-check";
        reject(action, response(action, RUN, "READY", "-"));
        reject(action, response(action, "-", "RUNNING", "-"));
        reject(action, response(action, "-", "READY", DIGEST));
        String ready = response(action, "-", "READY", "-");
        assertTrue(accepted(action, ready).contains("No automation run"));
    }

    @ParameterizedTest
    @ValueSource(strings={"CREATED","RUNNING","QUEUED_FOR_EXECUTION","SENT_TO_EXECUTION","QUEUED_FOR_TERMINATION"})
    void transitionalRunsNeedFollowup(String status) throws IOException {
        String text = accepted("rheo-run", response("rheo-run", RUN, status, "-"));
        assertTrue(text.contains(status));
        assertTrue(text.contains("rheo-status"));
        assertTrue(text.contains("Do not repeat"));
    }

    @ParameterizedTest
    @ValueSource(strings={"FAILED","ABORTED"})
    void unsuccessfulRunsHaveProminentWarnings(String status) throws IOException {
        String text = accepted("rheo-status", response("rheo-status", RUN, status, "-"));
        assertTrue(text.startsWith("RHEO RUN " + status));
        assertTrue(text.contains("logs"));
    }

    @Test void stateNeedsExactlyOneDigest() throws IOException {
        String action = "rheo-state";
        for (String value : List.of("-", "", DIGEST + "0", DIGEST.substring(1), DIGEST.toUpperCase(Locale.ROOT),
                "g".repeat(64), "secret-value"))
            reject(action, response(action, RUN, "FINISHED", value));
        String text = accepted(action, response(action, RUN, "FINISHED", DIGEST));
        assertTrue(text.contains("FINISHED"));
        assertFalse(text.contains("TRANSITION"));
    }

    @Test void malformedResponsesAndUnknownActionsAreRejected() {
        String action = "rheo-status";
        String row = response(action, RUN, "RUNNING", "-");
        for (String invalid : List.of("",row.substring(0,row.lastIndexOf('\t')), row + "\t", row + "\tsecret-value",
                row + "\r", row + "\n", row + "\n" + row, row.replace(VERSION, "secret-value\n"),
                row.replace(action, "rheo-run"))) reject(action,invalid);
        reject(action, null);
        reject(null, row);
        reject("status", response("status",RUN,"RUNNING","-"));
        for (String state : List.of("READY","COMPLETED","running","secret-value",""))
            reject(action, response(action,RUN,state,"-"));
        for (String other : List.of(action, "rheo-run"))
            reject(other, response(other,RUN,"RUNNING",DIGEST));
    }

    @Test void requiresCanonicalIdentifiers() {
        String action = "rheo-run";
        String row = response(action, RUN, "CREATED", "-");
        for (String id : List.of(AUTOMATION, PACKAGE, RUN)) {
            for (String invalid : List.of("-", "", "1-2-3-4-5", id.toUpperCase(Locale.ROOT),
                    id.replace("-",""), "g" + id.substring(1), id + " "))
                reject(action, row.replace(id, invalid));
        }
    }

    @Test void boundedVersion() throws IOException {
        String action = "rheo-status";
        String row = response(action, RUN, "FINISHED", "-");
        for (String version : List.of("", ".1", "-test", "_1", "+1", "=formula", "a/b", "a b", "a".repeat(129)))
            reject(action, row.replace(VERSION, version));
        accepted(action, row.replace(VERSION, "1".repeat(128)));
    }

    @Test void neverOverwritesExistingReport() throws IOException {
        Path file = Files.writeString(dir.resolve("automation.tsv"), "retained");
        var warnings = new ArrayList<String>();
        assertThrows(IOException.class, () -> SevenBridgesRheo.write("rheo-status",
                response("rheo-status", RUN, "FINISHED", "-"), dir, warnings));
        assertTrue(warnings.isEmpty());
        assertEquals("retained", Files.readString(file));
    }
}
