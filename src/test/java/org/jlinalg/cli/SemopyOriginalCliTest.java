/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

class SemopyOriginalCliTest {
    @TempDir Path dir;

    @Test void originalDefaultsAndExplicitSettings() {
        assertEquals(List.of("--objective","MLW","--solver","SLSQP","--information","expected",
                "--missing","source","--max-iterations","10000"), SemopyOriginalCli.settings(Map.of()));
        var settings = SemopyOriginalCli.settings(Map.of("objective","FIML","max-iterations","35","standardized","true",
                "robust-se","true","information","observed","missing","listwise"));
        assertTrue(settings.containsAll(List.of("FIML","35","--standardized","--robust-se","observed","listwise")));
        assertThrows(IllegalArgumentException.class, () -> SemopyOriginalCli.settings(Map.of("information","none","robust-se","true")));
        assertThrows(IllegalArgumentException.class, () -> SemopyOriginalCli.settings(Map.of("max-iterations","0")));
        assertThrows(IllegalArgumentException.class, () -> SemopyOriginalCli.settings(Map.of("objective","bogus")));
    }

    @Test void unavailableInputsAndMissingPythonAreActionable() throws Exception {
        prepare();
        var missing = dir.resolve("missing-python");
        assertEquals(3, run("absent", missing, "--data",dir.resolve("absent.tsv").toString()));
        assertTrue(Files.readString(dir.resolve("absent/WARNINGS.md")).contains("Restore --data"));
        assertEquals(3, run("unavailable", missing));
        assertTrue(Files.readString(dir.resolve("unavailable/WARNINGS.md")).contains("--python"));
        assertFalse(Files.exists(dir.resolve("unavailable/estimates.tsv")));
    }

    @Test void invalidSettingsAndExistingResultsArePreserved() throws Exception {
        prepare();
        assertEquals(2, run("invalid", dir.resolve("unused"), "--objective","unrecognized"));
        Files.createDirectory(dir.resolve("exists"));
        Files.writeString(dir.resolve("exists/original"),"keep");
        assertEquals(2, run("exists", dir.resolve("unused")));
        assertEquals("keep", Files.readString(dir.resolve("exists/original")));
    }

    @Test void genuineObservedEstimatesAndNonconvergenceWhenAvailable() throws Exception {
        String value = System.getenv("OMICSMATIC_SEMOPY_PYTHON");
        assumeTrue(value != null && Files.isRegularFile(Path.of(value)));
        Path python = Path.of(value);
        prepare();
        assertEquals(0, run("fit", python, "--standardized","true"));
        String table = Files.readString(dir.resolve("fit/estimates.tsv"));
        assertTrue(table.startsWith("lval\top\trval\tEstimate\tEst. Std\tStd. Err\tz-value\tp-value"));
        assertTrue(table.contains("m\t~\tx\t"));
        assertTrue(Files.readString(dir.resolve("fit/runtime.json")).contains("\"semopy\": \"2.3.11\""));
        assertEquals(2, run("failed", python, "--max-iterations","1"));
        assertTrue(Files.readString(dir.resolve("failed/optimizer-attempt.tsv")).contains("False"));
        assertFalse(Files.exists(dir.resolve("failed/estimates.tsv")));
    }

    @Test void sourceErrorsAndMissingPolicyWhenAvailable() throws Exception {
        String value = System.getenv("OMICSMATIC_SEMOPY_PYTHON");
        assumeTrue(value != null && Files.isRegularFile(Path.of(value)));
        Path python = Path.of(value);
        prepare();
        Files.writeString(dir.resolve("model.txt"),"y ~ absent\n");
        assertEquals(2, run("column",python));
        assertTrue(Files.readString(dir.resolve("column/WARNINGS.md")).contains("absent"));
        Files.writeString(dir.resolve("model.txt"),"m ~ x\ny ~ m + x\n");
        Files.writeString(dir.resolve("data.tsv"),"x\tm\ty\n1\tNA\tNA\n2\t3\t4\n");
        assertEquals(2,run("missing-error",python,"--missing","error"));
        assertEquals(3,run("short",python,"--missing","listwise"));
    }

    private void prepare() throws Exception {
        Files.writeString(dir.resolve("model.txt"),"m ~ x\ny ~ m + x\n");
        Files.writeString(dir.resolve("data.tsv"),"sample\tx\tm\ty\nA\t1\t3\t1\nB\t3\t4\t3\nC\t2\t0\t2\n"
                + "D\t3.5\t5\t4\nE\t7\t5\t8\nF\t4\t3\t6\nG\t6\t8\t7\nH\t0\t2\t4\n");
    }

    private int run(String name, Path python, String... extra) {
        var options = new java.util.LinkedHashMap<>(Map.of("model",dir.resolve("model.txt").toString(),
                "data",dir.resolve("data.tsv").toString(),"out",dir.resolve(name).toString(),"python",python.toString()));
        for (int i=0;i<extra.length;i+=2) options.put(extra[i].substring(2),extra[i+1]);
        var args = new ArrayList<String>();
        options.forEach((key,val) -> args.addAll(List.of("--"+key,val)));
        try (var messages = new PrintStream(new ByteArrayOutputStream(),true,StandardCharsets.UTF_8)) {
            return SemopyOriginalCli.run(args.toArray(String[]::new),messages,messages);
        }
    }
}
