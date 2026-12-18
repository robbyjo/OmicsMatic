/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PbsvCliTest {
    @TempDir Path dir;
    private static final String BANNER = "pbsv 2.9.0 (commit v2.9.0-2-gce1559a)";
    private static final String SIG = "#SVSIG\t1.7.0\n#PBSV_VERSION\t" + BANNER.substring(5)
            + "\n#BIO_SAMPLE_NAMES\tTEST\t0\n#CONTIG_LENGTH\tchr1\t2000\n";
    private final ByteArrayOutputStream stdout = new ByteArrayOutputStream();
    private final ByteArrayOutputStream stderr = new ByteArrayOutputStream();

    private int run(String... args) {
        return PbsvCli.run(args, new PrintStream(stdout), new PrintStream(stderr));
    }

    @Test void helpExplainsPrerequisitesAndNoCalls() {
        assertEquals(0,run("call","--help"));
        for (String option : List.of("SKIP3","FAIL2","NO_RESULT","--expected-version","--bam-index","--reads"))
            assertTrue(stdout.toString().contains(option));
    }

    @ParameterizedTest @ValueSource(strings={"other","--wrong","--out","--reads","--expected-version"})
    void invalidOptionsFail(String key) {
        assertEquals(2, run("call",key));
        assertTrue(stderr.toString().contains("FAIL2"));
    }

    @Test void cannotReplaceOriginal() throws Exception {
        Path d = Files.createDirectory(dir.resolve("existing"));
        Path content = Files.writeString(d.resolve("calls.vcf"), "previous");
        assertEquals(2, run("call","--out",d.toString()));
        assertEquals("previous",Files.readString(content));
        assertFalse(Files.exists(d.resolve("manifest.yaml")));
    }

    @ParameterizedTest @ValueSource(strings={"2.8.0","2.9.0","2.11.0","other"})
    void missingSoftwareIsDistinctFromUnsupportedEdition(String version) throws Exception {
        Path output=dir.resolve("out");
        int rc=version.equals("other") ? 2 : 3;
        assertEquals(rc,run("call","--out",output.toString(),"--bam","s.bam","--reference","a.fa",
                "--expected-version",version,"--reads","hifi"));
        String marker=rc==2?"FAIL2":"SKIP3";
        assertTrue(stderr.toString().contains(marker));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+rc));
        for (String n : List.of("run","calls.vcf","reads.svsig.gz","summary.tsv","variants.tsv"))
            assertFalse(Files.exists(output.resolve(n)));
    }

    private Path write(String data) throws IOException {
        Path p = dir.resolve("x.gz");
        try (var g = new GZIPOutputStream(Files.newOutputStream(p))) {
            g.write(data.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        return p;
    }

    @Test void countsDataAndChecksSource() throws Exception {
        assertEquals(0,PbsvCli.checkSignatures(write(SIG),"TEST",BANNER));
        assertEquals(2,PbsvCli.checkSignatures(write(SIG+"s\t0\tchr1\t10\nc\t0\tchr1\t100\n"),"TEST",BANNER));
        Path file = Files.writeString(dir.resolve("x.vcf"),"##fileformat=VCFv4.2\n##source="+BANNER+"\n");
        PbsvCli.checkSource(file,BANNER);
        assertThrows(IOException.class,()->PbsvCli.checkSource(file,"pbsv 2.11.0 (commit v2.11.0)"));
    }

    @ParameterizedTest @ValueSource(strings={"#SVSIG","#CONTIG_LENGTH","#BIO_SAMPLE_NAMES","#PBSV_VERSION","TEST","2.9.0"})
    void rejectMismatchedSignatureSource(String field) throws Exception {
        Path bad=write(SIG.replace(field,"other"));
        assertThrows(IOException.class,()->PbsvCli.checkSignatures(bad,"TEST",BANNER));
    }

    @Test void rejectTruncatedSignatureArchive() throws Exception {
        Path file=write(SIG+"x\t0\tchr1\n");
        byte[] b=Files.readAllBytes(file);
        Files.write(file,Arrays.copyOf(b,b.length-4));
        assertThrows(IOException.class,()->PbsvCli.checkSignatures(file,"TEST",BANNER));
    }
}
