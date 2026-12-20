/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class BamQcCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream err = new ByteArrayOutputStream();
    private final ByteArrayOutputStream out = new ByteArrayOutputStream();

    private int invoke(String... args) {
        err.reset();
        out.reset();
        return BamQcCli.run(args,new PrintStream(out),new PrintStream(err));
    }

    @Test void helpAndStrictOptions() {
        assertEquals(0,invoke("--help"));
        for (String key : List.of("counts","assess","run","SKIP3","FAIL2","SciPy","EXCLUDE","REVIEW"))
            assertTrue(out.toString().contains(key));
        assertEquals(2,invoke("merge"));
        assertEquals(2,invoke("assess","--chromosomes","1"));
        assertEquals(2,invoke("counts","--input","A","--input","B"));
        assertEquals(2,invoke("run","--out",dir.toString()));
    }

    private void failure(String mode, Path input, int code, String reason, String... more) throws IOException {
        Path dest = dir.resolve(mode+code);
        var args = new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(Arrays.asList(more));
        assertEquals(code,invoke(args.toArray(String[]::new)),err::toString);
        String message = Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(message.contains(reason),message);
        assertTrue(message.contains(code==2 ? "FAIL2" : "SKIP3"));
        assertTrue(err.toString().contains(reason));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        try (var content = Files.list(dest)) {
            assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                    content.map(f->f.getFileName().toString()).sorted().toList());
        }
        assertEquals(2,invoke(args.toArray(String[]::new)));
        assertEquals(message,Files.readString(dest.resolve("WARNINGS.md")));
    }

    @Test void distinguishMissingInputsAndBrokenRows() throws IOException {
        failure("assess",dir.resolve("missing.tsv"),3,"--input");
        Path bad = Files.writeString(dir.resolve("invalid"),"bad\n");
        failure("assess",bad,2,"ANALYSIS FAILED");
        failure("counts",bad,2,"chromosome","--chromosomes","1,1");
        failure("run",bad,3,"--bamqualcheck","--reference",bad.toString());
    }

    @Test void rejectUnrecognizedSummaryBeforeExecution() throws IOException {
        Path exe = Path.of(System.getProperty("java.home"),"bin",
                System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java");
        Path bad = Files.writeString(dir.resolve("invalid"),"bad\n");
        failure("run",bad,2,"unmodified","--reference",bad.toString(),"--bamqualcheck",exe.toString(),
                "--python",exe.toString(),"--summary-script",bad.toString());
    }

    @Test void compareCountersByLaneAndRejectInconsistentUpstream() throws IOException {
        var expected = List.of(new BamQcCounts.Lane("S","L",Map.of("total_read_pairs",123L)));
        String good = "sample_id S\nlane L\ntotal_read_pairs 123\nother 1 2\n";
        Path report = dir.resolve("original");
        BamQcOriginal.compare(Files.writeString(report,good),expected);
        for (String text : List.of("",good+good,good.replace("123","4"),good.replace("lane L","lane M"),
                good.replace("total_read_pairs","total_bps"),"sample_id S\nlane L\n"))
            assertThrows(IOException.class,()->BamQcOriginal.compare(Files.writeString(report,text),expected));
    }
}
