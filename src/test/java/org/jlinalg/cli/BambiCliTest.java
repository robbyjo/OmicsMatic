/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class BambiCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream err=new ByteArrayOutputStream();
    final ByteArrayOutputStream out=new ByteArrayOutputStream();

    private int run(String... args) {
        err.reset();
        out.reset();
        return BambiCli.run(args,new PrintStream(out),new PrintStream(err));
    }

    private String sheet() throws IOException {
        return Files.writeString(dir.resolve("tags.tsv"),"sequence\tname\tlibrary\tsample\tdescription\n"
                +"ACGT\tA\tLIB1\tS1\tfirst\nTGCA\tB\tLIB2\tS2\tsecond\n").toString();
    }

    private String reads() throws IOException {
        StringBuilder b=new StringBuilder("@HD\tVN:1.6\tSO:unsorted\n@RG\tID:1\tSM:input\tLB:pool\n");
        for (String tag : List.of("ACGT","ACGA","TGCA","NNNN")) {
            b.append("seq").append(tag).append("\t4\t*\t0\t0\t*\t*\t0\t0\tACGTA\tIIIII\tRG:Z:1\tBC:Z:")
                    .append(tag).append("\tQT:Z:IIII\n");
        }
        return Files.writeString(dir.resolve("reads.sam"),b).toString();
    }

    @Test void help() {
        assertEquals(0,run("--help"));
        for (String s : List.of("SKIP3","FAIL2","decode","i2b","run","--engine","0.11.1","0.14.0"))
            assertTrue(out.toString().contains(s));
        assertEquals(2,run("bcl"));
        assertEquals(2,run("decode","--lane","2"));
        assertEquals(2,run("i2b","--edition","1","--edition","1"));
        assertEquals(2,run("run","--out",dir.toString()));
    }

    @ParameterizedTest
    @ValueSource(strings={"0.11.1","0.11.2","0.12.0","0.12.1","0.12.2","0.13.1","0.14.0"})
    void decodeThroughCli(String edition) throws IOException {
        Path result=dir.resolve("new result");
        String[] args={"decode","--input",reads(),"--edition",edition,"--barcodes",sheet(),"--out",result.toString()};
        assertEquals(0,run(args),err::toString);
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("completed"));
        assertTrue(Files.readString(result.resolve("manifest.yaml")).contains(edition));
        assertEquals(Set.of("barcode_name\ttemplates","A\t2","B\t1","0\t1"),
                new HashSet<>(Files.readAllLines(result.resolve("assignments.tsv"))));
        Path cram=result.resolve("reads.cram");
        var digest=FollowupSupport.hash(cram);
        assertFalse(Files.exists(result.resolve("work")));
        assertEquals(2,run(args));
        assertEquals(digest,FollowupSupport.hash(cram));
    }

    private void failed(int code,String... args) throws IOException {
        Path dest=dir.resolve("status");
        var opts=new ArrayList<>(List.of(args));
        opts.addAll(List.of("--out",dest.toString()));
        assertEquals(code,run(opts.toArray(String[]::new)),err::toString);
        String marker=code==2 ? "FAIL2" : "SKIP3";
        assertTrue(err.toString().contains(marker));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        try (var stream=Files.list(dest)) {
            assertEquals(Set.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                    Set.copyOf(stream.map(p->p.getFileName().toString()).toList()));
        }
    }

    @Test void routedEditionWithLoggingDisabled() throws IOException {
        String[] args={"bambi","decode","--input",reads(),"--barcodes",sheet(),"--edition","0.11.1",
                "--out",dir.resolve("routed").toString(),"--no-log","--no-config"};
        assertEquals(0,JLinAlgCli.run(args,new PrintStream(out),new PrintStream(err)),err::toString);
        assertTrue(Files.isRegularFile(dir.resolve("routed/reads.cram")));
        assertTrue(Files.readString(dir.resolve("routed/manifest.yaml")).contains("0.11.1"));
    }

    @Test void noRuntime() throws IOException {
        failed(3,"run","--edition","0.11.1","--barcodes",sheet(),"--intensities","missing","--lane","1");
    }

    @Test void noSheet() throws IOException {
        failed(3,"decode","--input",reads(),"--barcodes","missing");
    }

    @Test void noIgnoredRuntimeOptions() throws IOException {
        failed(2,"decode","--executable","ignored");
    }

    @Test void unsupportedVersion() throws IOException {
        failed(2,"decode","--edition","1.4.0");
    }

    @Test void invalidThreshold() throws IOException {
        failed(2,"decode","--max-low-quality-to-convert","12");
    }

    @Test void missingBarcode() throws IOException {
        Path bad=Path.of(reads());
        Files.writeString(bad,Files.readString(bad).replace("BC:Z:ACGA","XX:Z:ACGA"));
        failed(2,"decode","--input",bad.toString(),"--barcodes",sheet());
    }
}
