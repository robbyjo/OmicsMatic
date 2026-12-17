/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PyArrowCliTest {
    @TempDir Path tmp;
    private Path input,out;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();

    @BeforeEach void setup() throws IOException {
        input=Files.writeString(tmp.resolve("data.tsv"),"eid\tdata_provider\tevent_dt\tread_2\tread_3\n1\t2\t15/05/2021\tA1\tB3\n");
        out=tmp.resolve("output");
    }

    private int run(String mode,Path path,String... options) {
        var args=new ArrayList<>(List.of(mode,"--input",path.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var ps=new PrintStream(messages);
        return PyArrowCli.run(args.toArray(String[]::new),ps,ps);
    }

    private void check(int code) throws IOException {
        var token=code==3?"SKIP3":"FAIL2";
        assertTrue(messages.toString().contains(token),messages::toString);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(token));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertFalse(Files.exists(out.resolve("cohort.tsv")));
        assertFalse(Files.exists(out.resolve("part-0.parquet")));
        assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void missingRuntime() throws IOException {
        assertEquals(3,run("ehr",input));
        assertTrue(messages.toString().contains("requirements.txt"));
        check(3);
    }
    @Test void missingSchema() throws IOException {
        assertEquals(3,run("ukb",input,"--schema",tmp.resolve("missing").toString()));
        check(3);
    }
    @Test void nonpositiveBlockSize() throws IOException {
        assertEquals(2,run("ehr",input,"--block-bytes","0"));
        check(2);
    }
    @Test void invalidTimeout() throws IOException {
        assertEquals(2,run("ehr",input,"--timeout","NaN"));
        check(2);
    }
    @Test void missingFile() throws IOException {
        assertEquals(3,run("project",tmp.resolve("absent"),"--columns","age"));
        check(3);
    }
    @Test void noParts() throws IOException {
        assertEquals(3,run("project",Files.createDirectory(tmp.resolve("empty")),"--columns","age"));
        check(3);
    }
    @Test void projectionNeedsFields() throws IOException {
        assertEquals(2,run("project",input));
        check(2);
    }
    @Test void duplicateProjectionFields() throws IOException {
        assertEquals(2,run("project",input,"--columns","event_dt,event_dt"));
        check(2);
    }
    @Test void emptyProjectionField() throws IOException {
        assertEquals(2,run("project",input,"--columns","read_2,"));
        check(2);
    }
    @Test void indexIsImplicit() throws IOException {
        assertEquals(2,run("project",input,"--columns","eid,read_3"));
        check(2);
    }
    @Test void missingExclusionFile() throws IOException {
        assertEquals(3,run("project",input,"--columns","read_3","--exclude",tmp.resolve("missing").toString()));
        check(3);
    }
    @Test void preserveExistingResults() throws IOException {
        Files.createDirectory(out);
        var old=Files.writeString(out.resolve("cohort.tsv"),"old\n");
        assertEquals(2,run("ehr",input));
        assertEquals("old\n",Files.readString(old));
        assertFalse(Files.exists(out.resolve("analysis-status.json")));
    }
    @Test void incompatibleOptions() {
        assertEquals(2,run("ehr",input,"--columns","event_dt"));
        assertTrue(messages.toString().contains("FAIL2"));
    }
}
