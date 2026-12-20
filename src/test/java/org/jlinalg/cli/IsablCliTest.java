/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IsablCliTest {
    @TempDir Path root;
    private static final String HEADER =
            "analysis_id\tapplication\tversion\ttarget_ids\treference_ids\toperation\tinput\tsha256\n";
    private static final String TARGET =
            "{\"pk\":11,\"system_id\":\"E1\",\"projects\":[{\"title\":\"Study\"}],"
            + "\"sample\":{\"individual\":{\"identifier\":\"Participant\"}}}";
    private static final String RESULT = ",\"results\":{\"reads\":\"/private/reads.gz\",\"metrics\":\"/private/info.csv\"}";
    private static String record(int id, String state, String parents, String target, String results) {
        return "{\"pk\":" + id + ",\"application\":{\"name\":\"MONDRIAN-QC\",\"version\":\"1\"},"
                + "\"status\":\"" + state + "\",\"targets\":[" + target + "],"
                + "\"analyses\":[" + parents + "],\"references\":[{\"pk\":7}]" + results + "}";
    }
    private Path invoke(int code, String rows, String jobs) throws IOException {
        Path src = Files.writeString(root.resolve("data.json"), "[" + rows + "]");
        Path dest = root.resolve("result");
        String[] args = jobs == null
                ? new String[]{"inventory","--analyses",src.toString(),"--application","MONDRIAN-QC",
                    "--individual","Participant","--project","Study","--out",dest.toString(),"--no-config","--no-log"}
                : new String[]{"run","--analyses",src.toString(),"--jobs",
                    Files.writeString(root.resolve("jobs.tsv"), HEADER + jobs).toString(),"--out",dest.toString()};
        var capture = new ByteArrayOutputStream();
        try (var stream = new PrintStream(capture)) {
            int actual = IsablCli.run(args, stream, stream);
            assertEquals(code, actual, capture.toString());
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        assertFalse(Files.readString(dest.resolve("manifest.yaml")).contains("Participant"));
        if (code != 0) {
            String prefix = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(prefix));
            assertTrue(capture.toString().contains(prefix));
        }
        return dest;
    }
    @Test void requireBothSelectorsOnOneTargetAndReturnAllMatches() throws IOException {
        String split = TARGET.replace("Study","Other") + "," + TARGET.replace("11","12").replace("Participant","Different");
        Path out = invoke(0, String.join(",",
                record(5,"SUCCEEDED","",TARGET,RESULT), record(3,"FINISHED","",TARGET,RESULT),
                record(1,"FINISHED","",split,RESULT), record(7,"STARTED","",TARGET,RESULT)), null);
        assertEquals(5, Files.readAllLines(out.resolve("results.tsv")).size());
        assertEquals("analysis_id\ttarget_id\tsystem_id\n3\t11\tE1\n5\t11\tE1\n",
                Files.readString(out.resolve("targets.tsv")).replace("\r\n","\n"));
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
    }
    @Test void missingResultsAndUnexpandedLinksAreVisible() throws IOException {
        Path out = invoke(3, record(5,"FINISHED","",TARGET,"") + "," +
                record(6,"SUCCEEDED","","{\"pk\":44}",RESULT), null);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("2 analyses"));
        assertEquals(1, Files.readAllLines(out.resolve("results.tsv")).size());
    }
    @Test void noMatchIsDistinctFromError() throws IOException {
        Path out = invoke(0, record(1,"STARTED","",TARGET,RESULT), null);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("no_result"));
    }

    private String job(int id) throws IOException {
        Path input = Files.writeString(root.resolve("reads"), "2\ta\tf\t1\tA\t!\tr:CB_x\tfalse\n");
        return id + "\tMONDRIAN-QC\t1\t11\t7\tcell-counts\treads\t" + FollowupSupport.hash(input) + "\n";
    }
    @Test void parentRunsFirstEvenWhenChildHasSmallerId() throws IOException {
        Path out = invoke(0, record(1,"STAGED","{\"pk\":2}",TARGET,"") + "," +
                record(2,"CREATED","",TARGET,",\"command\":\"never execute this\""), job(1) + job(2));
        String events = Files.readString(out.resolve("events.tsv")).replace("\r\n","\n");
        assertTrue(events.contains("2\tSUBMITTED\n2\tSTARTED\n2\tFINISHED\n1\tSUBMITTED\n1\tSTARTED\n1\tFINISHED"));
        assertTrue(Files.exists(out.resolve("jobs/1/cell-counts.tsv")));
        assertFalse(events.contains("SUCCEEDED"));
    }
    @Test void cycleStopsBeforeAnyDispatch() throws IOException {
        Path out = invoke(2, record(1,"CREATED","2",TARGET,"") + "," +
                record(2,"STAGED","1",TARGET,""), job(1) + job(2));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Cycle"));
        assertFalse(Files.exists(out.resolve("jobs")));
    }
    @Test void failOnAnyBindingMismatchBeforeRunningOthers() throws IOException {
        Path out = invoke(2, record(1,"CREATED","",TARGET,"") + "," +
                record(2,"CREATED","",TARGET,""), job(1) + job(2).replace("\t7\t","\t8\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Binding mismatch"));
        assertFalse(Files.exists(out.resolve("jobs")));
    }
    @Test void failedParentBlocksOnlyItsBranch() throws IOException {
        Path out = invoke(2, String.join(",", record(1,"CREATED","2",TARGET,""),
                record(2,"CREATED","",TARGET,""), record(3,"STAGED","",TARGET,"")),
                job(1) + job(2).replaceFirst("[0-9a-f]{64}", "0".repeat(64)) + job(3));
        String jobs = Files.readString(out.resolve("jobs.tsv"));
        assertTrue(jobs.contains("BLOCKED\t3"));
        assertTrue(jobs.contains("FAILED\t2"));
        assertFalse(Files.exists(out.resolve("jobs/1")));
        assertTrue(Files.exists(out.resolve("jobs/3/cell-counts.tsv")));
    }
    @Test void neverResubmitOrRestartAnExistingJob() throws IOException {
        String[] states = {"FAILED","REJECTED","SUBMITTED","STARTED","IN_PROGRESS","SUCCEEDED","FINISHED"};
        var rows = new java.util.ArrayList<String>();
        var jobs = new StringBuilder();
        for (int i = 0; i < states.length; i++) {
            rows.add(record(i + 1,states[i],"",TARGET,""));
            jobs.append(job(i + 1));
        }
        Path out = invoke(3, String.join(",",rows), jobs.toString());
        var result = Files.readAllLines(out.resolve("jobs.tsv"));
        assertEquals(5, result.stream().filter(s -> s.contains("HELD")).count());
        assertEquals(2, result.stream().filter(s -> s.contains("EXISTING")).count());
        assertFalse(Files.exists(out.resolve("jobs")));
    }
    @Test void unconfiguredWorkflowRequiresExplicitRuntime() throws IOException {
        Path out = invoke(3, record(1,"CREATED","",TARGET,""), job(1).replace("cell-counts","alignment"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--cromwell"));
        assertFalse(Files.exists(out.resolve("jobs")));
    }
    @Test void missingFileAndUnknownParentAreSkipped() throws IOException {
        Path out = invoke(3, record(1,"CREATED","",TARGET,"") + "," +
                record(2,"STAGED","8",TARGET,""), job(1).replace("reads","missing") + job(2));
        String jobs = Files.readString(out.resolve("jobs.tsv"));
        assertTrue(jobs.contains("SKIPPED\t3"));
        assertTrue(jobs.contains("BLOCKED\t3"));
        assertFalse(Files.exists(out.resolve("jobs")));
    }
}
