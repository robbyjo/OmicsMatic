/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HaploRegToolsCliTest {
    @TempDir Path folder;

    private int run(String... args) {
        try (var messages=new PrintStream(new ByteArrayOutputStream())) {
            return HaploRegToolsCli.run(args,messages,messages);
        }
    }

    @Test void lookupWithoutSourceIsSkipped() throws Exception {
        Path output=folder.resolve("skipped");
        assertEquals(3,run("--ids","rs1","--out",output.toString()));
        assertFalse(Files.exists(output.resolve("results.tsv")));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("--snapshot"));
    }

    @Test void annotationOnlyZerosStayMissingAndRawResponseCanBeReplayed() throws Exception {
        Path snapshot=Files.createDirectory(folder.resolve("saved"));
        String[] fields=new String[33];
        Arrays.fill(fields,".");
        fields[0]="Array2"; fields[1]="1234"; fields[2]="0"; fields[3]="0"; fields[4]="0";
        fields[5]="rs1";fields[6]="A";fields[7]="G";fields[32]="rs1";
        Path response=snapshot.resolve("rs1.tsv");
        Files.writeString(response,HaploRegToolsCli.HEADER+"\n"+String.join("\t",fields)+"\n");
        Files.writeString(snapshot.resolve("manifest.tsv"),HaploRegSource.MANIFEST+"\nrs1\tEUR\t1.1\t"+HaploRegSource.PROVIDER+"\t"+FollowupSupport.hash(response)+"\n");
        Path ids=folder.resolve("rsids.txt"),first=folder.resolve("first"),second=folder.resolve("second");
        Files.writeString(ids,"rs1\n");
        assertEquals(0,run("--input",ids.toString(),"--snapshot",snapshot.toString(),"--out",first.toString()));
        String[] cells=Files.readAllLines(first.resolve("results.tsv")).get(1).split("\t",-1);
        assertEquals("2",cells[2]);assertEquals("",cells[7]);assertEquals("",cells[8]);
        assertArrayEquals(Files.readAllBytes(response),Files.readAllBytes(first.resolve("source/rs1.tsv")));
        assertEquals(0,run("--ids","rs1","--snapshot",first.resolve("source").toString(),"--out",second.toString()));
        assertArrayEquals(Files.readAllBytes(first.resolve("results.tsv")),Files.readAllBytes(second.resolve("results.tsv")));
    }
}
