/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LtpiOriginalCliTest {
    @TempDir Path dir;
    int run(String operation, String output, String... options) throws Exception {
        var args=new ArrayList<>(List.of("--out",dir.resolve(output).toString(),"--gencov",input("g")));
        args.addAll(Arrays.asList(options));
        try (var stream=new PrintStream(new ByteArrayOutputStream())) {
            return LtpiOriginalCli.run(operation,args.toArray(String[]::new),stream,stream);
        }
    }
    String input(String name) throws Exception {
        return Files.writeString(dir.resolve(name),"T\n0.5\n").toString();
    }
    @Test void refusesInapplicableArgumentsAndMissingSourceInputs() throws Exception {
        assertEquals(2,run("select-original","a"));
        assertEquals(2,run("binary-original","b","--bin",input("x"),"--prevalence",input("p"),"--nsample","0"));
        assertEquals(2,run("quantitative-original","c","--con",input("q"),"--bout",dir.resolve("none").toString()));
        assertEquals(2,run("select-original","d","--pi","T","--rint"));
        assertEquals(2,run("binary-original","e","--Q","2"));
        assertEquals(2,run("select-original","f","--pi","T","--Q","0"));
    }
    @Test void missingRuntimePreservesInputsAndGivesSetupSteps() throws Exception {
        assertEquals(3,run("select-original","s","--source-dir",dir.resolve("absent").toString(),"--pi","T"));
        assertTrue(Files.readString(dir.resolve("s/WARNINGS.md")).contains("runtime_install.py"));
        assertTrue(Files.exists(dir.resolve("g")));
        assertFalse(Files.exists(dir.resolve("s/selected-traits.tsv")));
        Files.writeString(dir.resolve("LTPI.py"),"");
        assertEquals(3,run("binary-original","z","--bin",input("b"),"--prevalence",input("p"),
                "--rint","--source-dir",dir.toString(),"--python",dir.resolve("missing-python").toString()));
    }
    @Test void helpAndResourceCoverAllPublishedModesAndSeed() throws Exception {
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes)) {
            for (String op : List.of("binary-original","quantitative-original","select-original"))
                assertEquals(0,LtpiOriginalCli.run(op,new String[]{"--help"},stream,stream));
        }
        assertTrue(bytes.toString().contains("BINARY_OUTPUT/result"));
        try (var in=getClass().getResourceAsStream("/org/jlinalg/cli/ltpi/original.py")) {
            assertNotNull(in);
            var text=new String(in.readAllBytes(),StandardCharsets.UTF_8);
            assertTrue(text.contains("runpy.run_path(str(entry), run_name=\"__main__\")"));
            assertTrue(text.contains("np.random.seed(int(seed))"));
        }
    }
}
