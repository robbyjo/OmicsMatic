/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GenabelOriginalTest {
    @TempDir Path dir;

    @Test void familyHelpIncludesAllQualifiedRoutes() {
        var bytes=new ByteArrayOutputStream();
        try(var p=new PrintStream(bytes)) {
            assertEquals(0,GenabelOriginal.run(new String[]{"--help"},p,p));
            for (String op:new String[]{"polygenic-original","genabel polygenic ","rntransform"}) assertTrue(bytes.toString().contains(op),op);
            assertEquals(2,GenabelOriginal.run(new String[]{"fit-binary"},p,p));
        }
    }
    @Test void checksGaussianModelParametersAndKinshipMode() throws Exception {
        GenabelOriginal.validate(Map.of("trait","height","fix-h2","0","kinship-format","genabel-lower"));
        GenabelOriginal.validate(Map.of("trait","height","fix-h2","1"));
        assertThrows(IOException.class,()->GenabelOriginal.validate(Map.of("trait","x","fix-h2","2")));
        assertThrows(Exception.class,()->GenabelOriginal.validate(Map.of("trait","x","fix-h2","NaN")));
        assertThrows(IOException.class,()->GenabelOriginal.validate(Map.of("trait","x","kinship-format","grm")));
        assertThrows(IOException.class,()->GenabelOriginal.validate(Map.of("trait","x","factors","batch")));
    }
    @Test void missingInterpreterIsAnActionableSkipThroughMainCli() throws Exception {
        Path input=Files.writeString(dir.resolve("ph"),"id\theight\n01\t163\n");
        Path kin=Files.writeString(dir.resolve("k"),"id\t01\n01\t0.5\n");
        Path output=dir.resolve("out");var bytes=new ByteArrayOutputStream();
        try(var p=new PrintStream(bytes)) {
            assertEquals(3,JLinAlgCli.run(new String[]{"genabel","polygenic-original","--phenotypes",input.toString(),
                    "--kinship",kin.toString(),"--trait","height","--out",output.toString(),"--rscript",dir.resolve("absent.exe").toString(),
                    "--no-config","--no-log"},p,p));
        }
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Rscript"));
        assertFalse(Files.exists(output.resolve("polygenic.rds")));
    }
    @Test void refusesMissingSampleInputWithoutPublishingPartialResiduals() throws Exception {
        var out=dir.resolve("skipped");
        try(var text=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,GenabelOriginal.run(new String[]{"polygenic-original","--trait","Y","--phenotypes",dir.resolve("absent").toString(),"--kinship","k","--out",out.toString()},text,text));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("phenotypes"));
        assertFalse(Files.exists(out.resolve("residuals.tsv")));
    }
}
