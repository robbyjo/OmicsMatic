/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LdlinkrOriginalTest {
    @TempDir Path temp;
    private int run(String op,String input,String version,String... options) throws Exception {
        Path file=temp.resolve("variants-"+op+".txt");
        Files.writeString(file,input);
        var args=new ArrayList<>(List.of(op,"--input",file.toString(),"--runtime-version",version,
                "--out",temp.resolve("out-"+op).toString(),"--rscript",temp.resolve("missing-Rscript").toString()));
        args.addAll(List.of(options));
        try (var sink=new PrintStream(new ByteArrayOutputStream())) {
            return LdlinkrOriginal.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void validQueryWithMissingRuntimeProducesActionableSkip() throws Exception {
        assertEquals(3,run("proxy-original","rs456\n","1.4.0","--window","0","--pop","YRI,CEU"));
        assertTrue(Files.readString(temp.resolve("out-proxy-original/WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(temp.resolve("out-proxy-original/result.tsv")));
    }

    @Test void oldVersionRejectsAnUnsupportedBuild() throws Exception {
        assertEquals(2,run("hap-original","rs3\nrs4\n","1.1.2","--genome-build","grch38"));
        assertTrue(Files.readString(temp.resolve("out-hap-original/WARNINGS.md")).contains("grch37"));
    }

    @Test void rejectsDuplicateVariantsAndUnsupportedPopulations() throws Exception {
        assertEquals(2,run("hap-original","rs3\nrs3\n","1.4.0"));
        assertEquals(2,run("proxy-original","rs456\n","1.4.0","--pop","YRI,UNKNOWN"));
    }

    @Test void forbidsSupplyingTokensAsOptions() throws Exception {
        var bytes=new ByteArrayOutputStream();
        try (var sink=new PrintStream(bytes)) {
            assertEquals(2,LdlinkrOriginal.run(new String[]{"proxy-original","--token","forbidden-option-value"},sink,sink));
        }
        assertFalse(bytes.toString().contains("forbidden-option-value"));
    }
}
