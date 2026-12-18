/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class ChipZwartTest {
    @TempDir Path dir;

    @Test void retainsBoundedDiagnosticsFromRuleLogs() throws IOException {
        var run=Files.createDirectory(dir.resolve("run"));
        var logs=Files.createDirectories(run.resolve("DNAmapping/02_BAM/logs"));
        var main=file("chip-zwart.log","Workflow failed");
        var mark=Files.createDirectory(logs.resolveSibling("MarkDuplicates_logs"));
        Files.writeString(mark.resolve("T000001_MarkDuplicates.out"),"omit-start"+"x".repeat(9000)+"GATK failure");
        Files.writeString(logs.resolve("T000001.err"),"stream failed");
        Files.writeString(logs.resolve("T000001.log"),"samtools error");
        Files.writeString(logs.resolve("T000001.tsv"),"ignore table");
        Files.writeString(run.resolve("other.log"),"unrelated");
        ChipZwartRun.diagnostics(run,main);
        String text=Files.readString(main);
        assertTrue(text.startsWith("Workflow failed"));
        for (String value:List.of("GATK failure","stream failed","samtools error"))
            assertTrue(text.contains(value));
        for (String value:List.of("omit-start","ignore table","unrelated"))
            assertFalse(text.contains(value));
    }

    private String invoke(int exit,String... arguments) throws IOException {
        var stream=new ByteArrayOutputStream();
        try (var writer=new PrintStream(stream,true,UTF_8)) {
            assertEquals(exit,ChipZwartCli.run(arguments,writer,writer),stream.toString(UTF_8));
        }
        return stream.toString(UTF_8);
    }

    private Path file(String name,String value) throws IOException {
        return Files.writeString(dir.resolve(name),value);
    }

    private void diagnostic(int code,Path output,String console) throws IOException {
        String marker=code==3?"SKIP3":"FAIL2";
        assertTrue(console.contains(marker));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        try (var files=Files.list(output)) {
            assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                    files.map(p->p.getFileName().toString()).sorted().toList());
        }
    }

    @Test void dispatcherAndHelp() throws IOException {
        var bytes=new ByteArrayOutputStream();
        try (var out=new PrintStream(bytes,true,UTF_8)) {
            assertEquals(0,JLinAlgCli.run(new String[]{"chip-zwart","--help","--no-log","--no-config"},out,out));
        }
        String text=bytes.toString(UTF_8);
        for (var key:List.of("chip-zwart run","chip-zwart peaks","chip-zwart qc","SKIP3","FAIL2","0.1.2"))
            assertTrue(text.contains(key),key);
    }

    @Test void thresholdEqualityAndLiteralFilename() throws IOException {
        file("input one.narrowPeak","1\t4\t8\tA\t150\t.\t1\t4\t3\t0\n");
        Path result=dir.resolve("output with spaces");
        var log=invoke(0,"peaks","--directory",dir.toString(),"--out",result.toString());
        assertTrue(log.contains("WARNING"));
        assertTrue(Files.readString(result.resolve("peaks.tsv")).contains("input one.narrowPeak\t1\t4\t4\t1\t0\t0\t1"));
        assertTrue(Files.readString(result.resolve("summary.tsv")).contains("logq_eq_3\t1"));
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("\"completed\""));
    }

    @Test void existingOutputRemainsUntouched() throws IOException {
        Path save=file("keep","previous");
        assertTrue(invoke(2,"peaks","--directory",dir.toString(),"--out",save.toString()).contains("FAIL2"));
        assertEquals("previous",Files.readString(save));
    }

    @Test void missingDirectory() throws IOException {
        var result=dir.resolve("out");
        diagnostic(3,result,invoke(3,"peaks","--directory",dir.resolve("absent").toString(),"--out",result.toString()));
    }

    @Test void noPartialPeakTables() throws IOException {
        file("a.narrowPeak","1\t4\t8\tA\t150\t.\t1\t4\t3\t0\n");
        file("b.narrowPeak","1\t20\n");
        var result=dir.resolve("out");
        diagnostic(2,result,invoke(2,"peaks","--directory",dir.toString(),"--out",result.toString()));
    }

    @Test void noBam() throws IOException {
        var result=dir.resolve("out");
        diagnostic(3,result,invoke(3,"qc","--sample","target","--bam",dir.resolve("absent.bam").toString(),
                "--blacklist","mask.bed","--peaks","raw.peak","--mode","narrow","--out",result.toString()));
    }

    @ParameterizedTest @ValueSource(strings={"absent","ena","present","auto"})
    void noImplicitRuntimeOrGuessing(String umi) throws IOException {
        var result=dir.resolve("out");
        int rc=umi.equals("auto")?2:3;
        String p=file("in","unused").toString();
        var log=invoke(rc,"run","--umi",umi,"--runtime",dir.resolve("missing").toString(),
                "--genome",p,"--samples",p,"--blacklist",p,"--out",result.toString());
        diagnostic(rc,result,log);
        assertTrue(log.contains(rc==3?"install.py":"--umi"));
        assertFalse(Files.exists(dir.resolve("missing")));
    }

    @Test void versionOverrideIsRejected() throws IOException {
        var source=Files.createDirectories(dir.resolve("chip-zwart/workflow"));
        Files.writeString(source.resolve("DNAmapping.snakefile"),"changed");
        Files.writeString(source.resolve("peakcalling.snakefile"),"changed");
        var config=Files.createDirectories(dir.resolve("chip-zwart/config"));
        Files.writeString(config.resolve("configfile_DNAmapping.yaml"),"changed");
        Files.writeString(config.resolve("configfile_peakCalling.yaml"),"changed");
        file("chip-zwart/linux-64.lock","changed");
        var ex=assertThrows(IOException.class,()->ChipZwartRun.runtime(dir));
        assertTrue(ex.getMessage().contains("checksum"));
    }

    @ParameterizedTest @ValueSource(strings={"--unknown","--sample","--runtime","--genome","--peaks"})
    void rejectUnrelatedOptions(String option) throws IOException {
        assertTrue(invoke(2,"peaks",option,"x").contains("Unknown option"));
    }
}
