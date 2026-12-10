/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SmeOriginalCliTest {
    @TempDir Path root;

    private Path panel() throws IOException {
        Path prefix = root.resolve("study");
        var fam = new StringBuilder();
        for (int i=1;i<=30;i++) fam.append(i).append(" 1 0 0 0 -9\n");
        Files.writeString(root.resolve("study.fam"),fam);
        Files.writeString(root.resolve("study.bim"),"1 rs1 0 15 A C\n1 rs2 0 30 C G\n1 rs3 0 35 T C\n");
        byte[] bytes=new byte[3+3*8];
        bytes[0]=0x6c; bytes[1]=0x1b; bytes[2]=1;
        Files.write(root.resolve("study.bed"),bytes);
        var trait = new StringBuilder("FID IID height BMI\n");
        for(int i=30;i>=1;i--) trait.append(i).append(".0 ").append(i).append(".0 ").append(i==4?"NA":i).append(" 20\n");
        Files.writeString(root.resolve("trait.txt"),trait);
        return prefix;
    }

    @Test void explicitFamilyKeyAlignsPermutationsAndRetainsMissing() throws Exception {
        Path prefix=panel(),dir=Files.createDirectory(root.resolve("converted"));
        Files.writeString(root.resolve("ids"),"rs3\nrs1\n");
        var notes=new ArrayList<String>();
        var data=SmeOriginalInputs.write(prefix,root.resolve("trait.txt"),"height","fid",root.resolve("ids"),dir,notes);
        assertEquals(List.of(1,3),data.focal()); assertEquals(1,data.missing()); assertEquals("height",data.trait());
        assertEquals("4 1 NA",Files.readAllLines(dir.resolve("phenotype.txt")).get(4));
        assertEquals("1\trs1\t0\t15\tA\tC",Files.readAllLines(dir.resolve("panel.bim")).get(0));
        assertTrue(notes.stream().anyMatch(x->x.contains("30 unique decimal integer")));
    }

    @Test void wrongSampleKeyAndUnselectedTraitFail() throws Exception {
        Path p=panel();
        assertThrows(IOException.class,()->SmeOriginalInputs.write(p,root.resolve("trait.txt"),"height","fid-iid",null,
                Files.createDirectory(root.resolve("first")),new ArrayList<>()));
        var ex=assertThrows(IOException.class,()->SmeOriginalInputs.write(p,root.resolve("trait.txt"),null,"fid",null,
                Files.createDirectory(root.resolve("second")),new ArrayList<>()));
        assertTrue(ex.getMessage().contains("--trait"));
    }

    @Test void literalFamilyIdsWinAndAmbiguousNumericAliasesFail() throws Exception {
        Path prefix=panel(),fam=root.resolve("study.fam"),y=root.resolve("trait.txt");
        var famRows=new ArrayList<>(Files.readAllLines(fam));
        famRows.set(1,"1.0 1 0 0 0 -9");
        Files.write(fam,famRows);
        var rows=new ArrayList<>(Files.readAllLines(y));
        rows.set(30,"1 1.0 1 20");
        rows.set(29,"1.0 2.0 2 20");
        Files.write(y,rows);
        SmeOriginalInputs.write(prefix,y,"height","fid",null,Files.createDirectory(root.resolve("exact")),new ArrayList<>());
        rows.set(29,"1.00 2.0 2 20");
        Files.write(y,rows);
        var ex=assertThrows(IOException.class,()->SmeOriginalInputs.write(prefix,y,"height","fid",null,
                Files.createDirectory(root.resolve("ambiguous")),new ArrayList<>()));
        assertTrue(ex.getMessage().toLowerCase().contains("ambiguous"));
    }

    @Test void missingRLibraryReturnsActionableSkip() throws Exception {
        Path p=panel(),out=root.resolve("out");
        try (var stream=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,SmeOriginalCli.run(new String[]{"--bfile",p.toString(),"--phenotypes",root.resolve("trait.txt").toString(),
                    "--trait","height","--sample-key","fid","--blocks","2","--seed","123","--r-library",root.resolve("missing").toString(),
                    "--out",out.toString()},stream,stream));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("runtime_install.R"));
        assertFalse(Files.exists(out.resolve("results.tsv"))); assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void excessiveBlocksAndUnsupportedVersionFail() throws Exception {
        Path p=panel(),out=root.resolve("bad");
        var args=new String[]{"--bfile",p.toString(),"--phenotypes",root.resolve("trait.txt").toString(),"--trait","height",
                "--sample-key","fid","--blocks","100","--out",out.toString()};
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(2,SmeOriginalCli.run(args,stream,stream));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("exceeds"));
            assertEquals(2,SmeOriginalCli.run(new String[]{"--version","2.0.3","--out",root.resolve("unknown").toString()},stream,stream));
        }
    }
}
