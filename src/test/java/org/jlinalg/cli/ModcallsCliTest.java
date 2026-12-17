/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class ModcallsCliTest {
    // Synthetic output rows. The two formats put modified and canonical counts in opposite order.
    private static final String MB6 = "toy\t0\t1\t6mA\t904\t+\t0\t1\t0,0,0\t21\t73.68\t5\t14\t2\t0\t0\n";
    private static final String EMPTY = "toy\t1\t2\t6mA\t0\t-\t1\t2\t0,0,0\t0\tnan\t0\t0\t0\t0\t0\n";
    private static final String MB5 = "toy\t2\t3\t5mC\t1000\t+\t2\t3\t0,0,0\t21\t47.62\t11\t10\t0\t0\t0\n";
    private static final String MK = "toy\t0\t1\ta\t3\t+\t0\t1\t255,0,0\t3\t66.67\t2\t1\t0\t0\t18\t0\t0\n";
    private static final String MK2 = "toy\t8\t9\ta\t4\t+\t8\t9\t255,0,0\t4\t50.00\t2\t2\t0\t0\t17\t0\t0\n";

    @TempDir Path dir;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();

    private Path output(String name) { return dir.resolve("results").resolve(name); }
    private String messages() { return log.toString(StandardCharsets.UTF_8); }

    private void invoke(int expected, String... args) {
        try (var stream = new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int actual = ModcallsCli.run(args,stream,stream);
            assertEquals(expected,actual,this::messages);
        }
    }

    private void summarize(int expected,String tool,String mark,String data,String... extra) throws IOException {
        Path bed = dir.resolve("input file.tsv");
        if (data!=null) Files.writeString(bed,data);
        var args = new ArrayList<>(List.of("summarize","--tool",tool,"--mark",mark,
                "--bed",bed.toString(),"--out",output("").toString()));
        args.addAll(List.of(extra));
        invoke(expected,args.toArray(String[]::new));
        if (data!=null) assertEquals(data,Files.readString(bed));
    }

    /** These are presence checks only. There is deliberately no executable on disk. */
    private void runWithMissingRuntime(int expected,String tool,String... extra) throws IOException {
        preflight(expected,tool,"",extra);
    }

    private void preflight(int expected,String tool,String omit,String... extra) throws IOException {
        Path bam = dir.resolve("sample.bam");
        Path ref = dir.resolve("genome.fa");
        for (var file : List.of(bam,ref,dir.resolve("sample.bam.bai"),dir.resolve("genome.fa.fai")))
            if (!file.getFileName().toString().equals(omit)) Files.writeString(file,"placeholder\n");
        var args = new ArrayList<>(List.of("run","--tool",tool,"--mark","6mA",
                "--bam",bam.toString(),"--reference",ref.toString(),
                "--executable",dir.resolve("absent-program").toString(),"--out",output("").toString()));
        args.addAll(List.of(extra));
        invoke(expected,args.toArray(String[]::new));
    }

    private void state(String expected) throws IOException {
        String json=Files.readString(output("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(json.contains("\"exit_code\":0"),json);
        assertTrue(json.contains("\"status\":\""+expected+"\""),json);
        assertTrue(Files.isRegularFile(output("WARNINGS.md")));
    }

    private Map<String,String> summary() throws IOException {
        var lines=Files.readAllLines(output("summary.tsv"));
        assertEquals(2,lines.size());
        var columns=lines.get(0).split("\t",-1);
        var values=lines.get(1).split("\t",-1);
        assertEquals(columns.length,values.length);
        var fields=new HashMap<String,String>();
        for (int i=0;i<columns.length;i++) assertNull(fields.put(columns[i],values[i]));
        return fields;
    }

    private void complete(int sites,int valid,int modified) throws IOException {
        state("complete");
        var details=Files.readAllLines(output("run-1/sites.tsv"));
        assertEquals(sites+1,details.size());
        assertTrue(details.get(1).contains("toy"));
        var fields=summary();
        assertEquals("OK",fields.get("status"));
        assertEquals("unverified",fields.get("version"));
        assertEquals("NA",fields.get("threshold"));
        assertEquals(Integer.toString(sites),fields.get("covered"));
        assertEquals(Integer.toString(valid),fields.get("valid"));
        assertEquals(Integer.toString(modified),fields.get("modified"));
        assertEquals(Integer.toString(valid-modified),fields.get("canonical"));
        assertEquals((double) modified/valid,Double.parseDouble(fields.get("fraction")),1e-14);
    }

    @Test void helpDoesNotRequireAnyFiles() {
        invoke(0,"--help");
        assertTrue(messages().contains("summarize"));
        assertTrue(messages().contains("run"));
    }

    @Test void modbamAdenineExcludesAmbiguousCallsFromValidCoverage() throws IOException {
        summarize(0,"modbam2bed","6mA",MB6);
        complete(1,19,14);
    }

    @Test void modbamCytosineReadsCanonicalThenModifiedCounts() throws IOException {
        summarize(0,"modbam2bed","5mC",MB5);
        complete(1,21,10);
    }

    @Test void modkitAggregatesCountsAcrossUnequalDepths() throws IOException {
        summarize(0,"modkit","6mA",MK+MK2);
        complete(2,7,4);
        assertEquals("35",summary().get("filtered"));
    }

    @Test void zeroValidCoverageIsNotAZeroModificationEstimate() throws IOException {
        summarize(0,"modbam2bed","6mA",EMPTY);
        state("NO_RESULT");
        assertEquals("NA",summary().get("fraction"));
        assertEquals("0",summary().get("covered"));
        assertTrue(Files.readString(output("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void missingTableIsSkipped() throws IOException {
        summarize(3,"modkit","6mA",null);
        assertTrue(messages().contains("SKIP3"),this::messages);
        assertTrue(Files.readString(output("WARNINGS.md")).contains("input file.tsv"));
        assertFalse(Files.exists(output("summary.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings={"sample.bam.bai","genome.fa.fai"})
    void missingIndexIsIdentifiedBeforeProbingRuntime(String file) throws IOException {
        preflight(3,"modkit",file);
        assertTrue(messages().contains(file),this::messages);
        assertFalse(Files.exists(output("version.txt")));
    }

    @Test void thresholdOneIsValidAndMissingProgramIsSkipped() throws IOException {
        runWithMissingRuntime(3,"modkit","--thresholds","0.25,1","--threads","1");
        assertTrue(messages().contains("SKIP3"),this::messages);
    }

    @Test void modbamMissingProgramIsSkipped() throws IOException {
        runWithMissingRuntime(3,"modbam2bed");
        assertTrue(messages().contains("SKIP3"),this::messages);
    }

    @Test void existingDestinationIsPreserved() throws IOException {
        Files.createDirectory(output(""));
        Files.writeString(output("summary.tsv"),"previous analysis\n");
        summarize(2,"modkit","6mA",MK);
        assertEquals("previous analysis\n",Files.readString(output("summary.tsv")));
        assertFalse(Files.exists(output("analysis-status.json")));
    }

    @Test void rejectsMalformedRowAfterValidInput() throws IOException {
        summarize(2,"modkit","6mA",MK+"toy\t4\t5\n");
        assertTrue(messages().contains("FAIL2"),this::messages);
        assertFalse(Files.exists(output("summary.tsv")));
    }

    @Test void rejectsModkitRowsInModbamTable() throws IOException {
        summarize(2,"modbam2bed","6mA",MK);
    }

    @Test void rejectsModbamRowsInModkitTable() throws IOException {
        summarize(2,"modkit","6mA",MB6);
    }

    @Test void rejectsMismatchedRequestedMark() throws IOException {
        summarize(2,"modbam2bed","5mC",MB6);
    }

    @Test void rejectsUnsupportedModkitMark() throws IOException {
        summarize(2,"modkit","5mC",MK);
    }

    @Test void rejectsNonNumericCounts() throws IOException {
        summarize(2,"modbam2bed","6mA",MB6.replace("\t14\t","\tbroken\t"));
    }

    @Test void rejectsSpaceSeparatedInput() throws IOException {
        summarize(2,"modkit","6mA",MK.replace('\t',' '));
    }

    @ParameterizedTest
    @ValueSource(strings={"--threads","--thresholds","--unknown"})
    void rejectsRunOnlyAndUnknownSummaryFlags(String flag) throws IOException {
        summarize(2,"modkit","6mA",MK,flag,"1");
    }

    @Test void modbamCannotAcceptModkitThresholds() throws IOException {
        runWithMissingRuntime(2,"modbam2bed","--thresholds","0.5");
    }

    @ParameterizedTest
    @ValueSource(strings={"0","1.001","NaN","0.5,0.5","0.4,0.40","0.500000001,0.500000002","0.3,,0.9"})
    void invalidProbabilityListsFailBeforeStartingRuntime(String values) throws IOException {
        runWithMissingRuntime(2,"modkit","--thresholds",values);
    }

    @ParameterizedTest
    @ValueSource(strings={"0","1.5"})
    void invalidThreadCountFailsBeforeStartingRuntime(String value) throws IOException {
        runWithMissingRuntime(2,"modkit","--threads",value);
    }
}
