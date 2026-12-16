/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CcGwasCliTest {
    @TempDir Path tmp;

    int run(String... options) {
        var args = new ArrayList<>(List.of("analyze-original","--out",tmp.resolve("out").toString()));
        args.addAll(List.of(options));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return CcGwasCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void helpNamesInputFormatAndInstaller() throws Exception {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes); var worker = CcGwasCli.class.getResourceAsStream(CcGwasCli.WORKER)) {
            assertEquals(0,CcGwasCli.run(new String[]{"analyze-original","--help"},stream,stream));
            assertTrue(bytes.toString().contains("Neff"));
            assertTrue(bytes.toString().contains("ccgwas_original_install.R"));
            assertNotNull(worker);
            assertTrue(new String(worker.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8).contains(CcGwasCli.COMMIT));
        }
    }

    @Test void missingSummaryStatisticsSkip() throws Exception {
        assertEquals(3,run("--a",tmp.resolve("a.gz").toString()));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("--a"));
        assertFalse(Files.exists(tmp.resolve("out/result.results.gz")));
    }

    @Test void missingOptionalThirdStudyIsNeverSilentlyDropped() throws Exception {
        var input = Files.createFile(tmp.resolve("first"));
        assertEquals(3,run("--a",input.toString(),"--b",input.toString(),"--parameters",input.toString(),
                "--case-case",tmp.resolve("missing").toString()));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("--case-case"));
    }

    @Test void unavailableRscriptSkipsWithPrivateInstallAction() throws Exception {
        var input = Files.createFile(tmp.resolve("stats"));
        assertEquals(3,run("--a",input.toString(),"--b",input.toString(),"--parameters",input.toString(),
                "--rscript",tmp.resolve("missing-Rscript").toString()));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(tmp.resolve("out/ccgwas-worker.R")));
    }

    @Test void invalidSaveAllFails() throws Exception {
        assertEquals(2,run("--save-all","yes"));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("--save-all"));
        assertFalse(Files.exists(tmp.resolve("out/result.results.ALL.gz")));
    }

    @Test void missingParameterArgumentIsAnInputError() {
        assertEquals(2,run());
    }
}
