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

class SteinbockOriginalTest {
    @TempDir Path temp;

    private int run(String... args) {
        var output = new PrintStream(new ByteArrayOutputStream());
        return SteinbockOriginal.run(args,output,output);
    }

    @Test void missingRawAndModelGiveActionableSkips() throws IOException {
        Path out=temp.resolve("skip");
        assertEquals(3,run("--operation","preprocess","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--raw"));
        Path panel=Files.writeString(temp.resolve("panel.csv"),"channel,name,deepcell\nY,Y,1\nZ,Z,2\n");
        assertEquals(3,run("--operation","mesmer","--images",temp.toString(),"--panel",panel.toString(),"--out",temp.resolve("model").toString()));
        assertTrue(Files.readString(temp.resolve("model/WARNINGS.md")).contains("--model"));
    }

    @Test void invalidModeEditionOrInapplicableOptionFails() {
        assertEquals(2,run("--operation","unsupported","--out",temp.resolve("a").toString()));
        assertEquals(2,run("--operation","preprocess","--edition","latest","--out",temp.resolve("b").toString()));
        assertEquals(2,run("--operation","regionprops","--aggregation","median","--out",temp.resolve("c").toString()));
    }

    @Test void missingInterpreterDoesNotCreateMeasurements() {
        Path out=temp.resolve("runtime");
        assertEquals(3,run("--operation","preprocess","--raw",temp.toString(),"--python",temp.resolve("absent-python").toString(),"--out",out.toString()));
        assertFalse(Files.exists(out.resolve("data")));
        assertFalse(Files.exists(out.resolve("original.py")));
    }

    @Test void explicitEditionAndPathsStaySeparateCommandArguments() throws IOException {
        Path masks=Files.createDirectory(temp.resolve("label maps"));
        var args=SteinbockOriginal.arguments(Map.of("operation","neighbors","masks",masks.toString(),
                "edition","0.16.4","neighbor-type","centroids","kmax","2"));
        assertTrue(args.contains(masks.toAbsolutePath().toString()));
        assertEquals("0.16.4",args.get(args.indexOf("--edition")+1));
        assertEquals("centroids",args.get(args.indexOf("--neighbor-type")+1));
    }

    @Test void resultVerificationRequiresCorrectEditionAndExactFileHashes() throws IOException {
        Path dir=Files.createDirectory(temp.resolve("verified"));
        Path file=Files.createDirectories(dir.resolve("data")).resolve("one.csv");
        Files.writeString(file,"Object,Marker\n1,3\n");
        Files.writeString(dir.resolve("runtime.tsv"),"key\tvalue\nsteinbock\t0.16.3\noperation\tintensities\nfiles\t1\n");
        Files.writeString(dir.resolve("outputs.tsv"),"file\tsha256\ndata/one.csv\t"+FollowupSupport.hash(file)+"\n");
        assertEquals("1",SteinbockOriginal.verify(dir,"intensities","0.16.3").get("files"));
        assertThrows(IOException.class,()->SteinbockOriginal.verify(dir,"intensities","0.16.4"));
        Files.writeString(file,"Object,Marker\n1,4\n");
        assertThrows(IOException.class,()->SteinbockOriginal.verify(dir,"intensities","0.16.3"));
    }

    @Test void incompleteBatchOrDuplicateOutputFailsVerification() throws IOException {
        Path dir=Files.createDirectory(temp.resolve("partial"));
        Path file=Files.createDirectories(dir.resolve("data")).resolve("one.csv");
        Files.writeString(file,"Object,area\n");
        Files.writeString(dir.resolve("runtime.tsv"),"key\tvalue\nsteinbock\t0.16.4\noperation\tregionprops\nfiles\t2\n");
        String row="data/one.csv\t"+FollowupSupport.hash(file)+"\n";
        Files.writeString(dir.resolve("outputs.tsv"),"file\tsha256\n"+row);
        assertThrows(IOException.class,()->SteinbockOriginal.verify(dir,"regionprops","0.16.4"));
        Files.writeString(dir.resolve("outputs.tsv"),"file\tsha256\n"+row+row);
        assertThrows(IOException.class,()->SteinbockOriginal.verify(dir,"regionprops","0.16.4"));
    }
}
