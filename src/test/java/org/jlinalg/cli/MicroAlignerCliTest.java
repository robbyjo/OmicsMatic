/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class MicroAlignerCliTest {
    @TempDir Path root;
    private Path table, report, output;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private static final String CYCLES = "cycle\tfile\n1\tfirst file.tif\n2\tsecond.tif\n";
    private static final String HEADER = "cycle\tchannels\theight\twidth\tdtype\ta00\ta01\ta02\ta10\ta11\ta12"
            + "\tnmi_before\tnmi_after\tmax_flow\timage_sha256\tflow_sha256\n";
    private static final String IDENTITY = "1\t0\t0\t0\t1\t0";
    private static final String SHIFT = "1\t0\t-10\t0\t1\t5";
    private String first, second;

    private String digest(String name) throws IOException {
        return FollowupSupport.hash(Files.writeString(root.resolve(name),name));
    }

    @BeforeEach void fixture() throws IOException {
        table = Files.writeString(root.resolve("cycles.tsv"),CYCLES);
        digest("first file.tif");
        digest("second.tif");
        output = root.resolve("new");
        Files.writeString(root.resolve("versions.tsv"),"package\tversion\nmicroaligner\t1.0.0\n"
                +"source_sha256\t9bea03cba676193c9ea27708d3e8fd1dc1f0f0828c7f7b940fec43f09cbfd6d7\n");
        first = "1\t2\t300\t550\tuint16\t"+IDENTITY+"\t1\t1\t0\t"+digest("aligned-1.tif")+"\t-\n";
        second = "2\t2\t300\t550\tuint16\t"+SHIFT+"\t0.1\t0.8\t3\t"+digest("aligned-2.tif")
                +"\t"+digest("flow-2.npy")+"\n";
        report = Files.writeString(root.resolve("alignment.tsv"),HEADER+first+second);
    }

    private int run(String... extra) {
        var args = new ArrayList<>(List.of("register","--cycles",table.toString(),"--out",output.toString(),
                "--reference-channel","2","--python",root.resolve("no-python").toString()));
        args.addAll(List.of(extra));
        var stream = new PrintStream(log);
        return MicroAlignerCli.run(args.toArray(String[]::new),stream,stream);
    }

    private void skipped() throws IOException {
        assertEquals(3,run(),log.toString());
        assertTrue(log.toString().contains("SKIP3"));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(output.resolve("alignment.tsv")));
    }

    @Test void missingInterpreterSkips() throws IOException { skipped(); }

    @Test void missingCycleSkips() throws IOException {
        Files.delete(root.resolve("second.tif"));
        skipped();
    }

    @Test void tableRelativeInputsKeepOrder() throws IOException {
        var files = MicroAlignerCli.images(table);
        assertEquals(2,files.size());
        assertEquals("first file.tif",files.get(0).path().getFileName().toString());
        assertEquals("second.tif",files.get(1).path().getFileName().toString());
    }

    @ParameterizedTest @ValueSource(strings={"1\tfirst file.tif\n","1\tfirst file.tif\n1\tsecond.tif\n",
            "1\tfirst file.tif\n2\t./first file.tif\n","2\tsecond.tif\n","1\tfirst file.tif\n3\tsecond.tif\n"})
    void invalidOrderOrRepeatedPathFails(String rows) throws IOException {
        Files.writeString(table,"cycle\tfile\n"+rows);
        assertEquals(2,run(),log.toString());
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2"));
    }

    @Test void invalidModeFailsBeforeLaunching() {
        assertEquals(2,run("--mode","unknown"));
        assertTrue(log.toString().contains("--mode"));
    }

    @Test void zeroTimeoutFails() { assertEquals(2,run("--timeout","0")); }

    @Test void unknownOptionRejected() {
        assertEquals(2,run("--option","x"));
        assertFalse(Files.exists(output));
    }

    @Test void existingResultsArePreserved() throws IOException {
        Files.createDirectory(output);
        Files.writeString(output.resolve("notes"),"keep");
        assertEquals(2,run());
        assertEquals("keep",Files.readString(output.resolve("notes")));
    }

    private void rejected() {
        assertThrows(IOException.class,() -> MicroAlignerCli.audit(root,2,2,true,new ArrayList<>()));
    }

    @Test void validatesExactOutputSet() throws IOException {
        var warnings = new ArrayList<String>();
        var files = MicroAlignerCli.audit(root,2,2,true,warnings);
        assertEquals(5,files.size());
        assertTrue(warnings.isEmpty());
        assertTrue(files.contains(root.resolve("flow-2.npy")));
    }

    @Test void featureOnlyAndNoImprovementWarn() throws IOException {
        String row = "2\t2\t300\t550\tuint16\t"+IDENTITY+"\t0.7\t0.6\t0\t"+digest("aligned-2.tif")+"\t-\n";
        Files.writeString(report,HEADER+first+row);
        var warnings = new ArrayList<String>();
        assertEquals(4,MicroAlignerCli.audit(root,2,2,false,warnings).size());
        assertEquals(2,warnings.size());
    }

    @ParameterizedTest @ValueSource(strings={"0\t0\t2\t0\t1\t3","NaN\t0\t2\t0\t1\t3","1\t0\t2\t0\t1\tInfinity"})
    void invalidAffineFails(String matrix) throws IOException {
        Files.writeString(report,HEADER+first+second.replace(SHIFT,matrix));
        rejected();
    }

    @Test void referenceMustRemainFixed() throws IOException {
        Files.writeString(report,HEADER+first.replace(IDENTITY,SHIFT)+second);
        rejected();
    }

    @Test void changedShapeFails() throws IOException {
        Files.writeString(report,HEADER+first+second.replace("550","551"));
        rejected();
    }

    @Test void missingCycleReportFails() throws IOException {
        Files.writeString(report,HEADER+first);
        rejected();
    }

    @Test void alteredImageFails() throws IOException {
        Files.writeString(root.resolve("aligned-2.tif"),"changed");
        rejected();
    }

    @Test void missingFlowFails() throws IOException {
        Files.delete(root.resolve("flow-2.npy"));
        rejected();
    }

    @Test void changedVersionFails() throws IOException {
        Files.writeString(root.resolve("versions.tsv"),"package\tversion\nmicroaligner\t1.0.1\n");
        rejected();
    }
}
