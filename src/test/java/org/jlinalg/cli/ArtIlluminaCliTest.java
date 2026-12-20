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

class ArtIlluminaCliTest {
    @TempDir Path tmp;
    private Path run(int code,String... args) throws Exception {
        var a=new ArrayList<String>(Arrays.asList(args));
        Path dir=tmp.resolve("new output");
        a.addAll(List.of("--out",dir.toString()));
        var text=new ByteArrayOutputStream();
        try (var stream=new PrintStream(text)) {
            assertEquals(code,ArtIlluminaCli.run(a.toArray(String[]::new),stream,stream),text.toString());
        }
        return dir;
    }
    private Path data(String name,String content) throws Exception { return Files.writeString(tmp.resolve(name),content); }
    private String record(String tag,int mate) {
        return "@"+tag+"/"+mate+"\n"+"A".repeat(149)+"N\n+\n"+"?".repeat(140)+"!".repeat(10)+"\n";
    }
    @ParameterizedTest @ValueSource(strings={"run","check","plan","qv"})
    void skipsWhenMissing(String mode) throws Exception {
        Path dir=run(3,mode);
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"status\":\"skipped\""));
        assertFalse(Files.exists(dir.resolve("reads")));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
    }
    @Test void checkCountsAndRecordsInputs() throws Exception {
        Path a=data("left.fq",record("id",1)), b=data("right.fq",record("id",2));
        Path dir=run(0,"check","--first",a.toString(),"--second",b.toString());
        assertEquals("pairs\tbases\tq30\tambiguous\n1\t300\t280\t2\n",Files.readString(dir.resolve("check.tsv")));
        String meta=Files.readString(dir.resolve("manifest.yaml"));
        assertTrue(meta.contains(FollowupSupport.hash(a)) && meta.contains(FollowupSupport.hash(b)));
        assertTrue(meta.contains("completed"));
    }
    @Test void emptyCheckIsNotCompleted() throws Exception {
        Path dir=run(0,"check","--first",data("r1","").toString(),"--second",data("r2","").toString());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("NO_RESULT"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("no_result"));
    }
    @Test void originalOutputIsPreserved() throws Exception {
        var f=Files.createDirectory(tmp.resolve("new output")).resolve("preserve");
        Files.writeString(f,"data");
        run(2,"check");
        assertEquals("data",Files.readString(f));
        assertFalse(Files.exists(f.resolveSibling("WARNINGS.md")));
    }
    @Test void wrongPairsAreFailed() throws Exception {
        Path dir=run(2,"check","--first",data("r1",record("a",1)).toString(),"--second",data("r2",record("b",2)).toString());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("check.tsv")));
    }
    @ParameterizedTest @ValueSource(strings={"plan","qv"})
    void invalidDataCannotPublishTables(String mode) throws Exception {
        Path dir=run(2,mode,mode.equals("plan")?"--seeds":"--table",data("bad","corrupt\n").toString());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("plan.tsv")));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
    }
    @ParameterizedTest @ValueSource(strings={"seed","extra","timeout","runtime","sample","executable"})
    void noOverridingProfileInCheck(String key) throws Exception {
        assertFalse(Files.exists(run(2,"check","--"+key,"x")));
    }
    @Test void duplicateArgument() throws Exception {
        assertFalse(Files.exists(run(2,"plan","--seeds","a","--seeds","b")));
    }
    @Test void explainsMissingSoftwareAndData() throws Exception {
        var text=new ByteArrayOutputStream();
        try (var stream=new PrintStream(text)) {
            assertEquals(0,ArtIlluminaCli.run(new String[]{"--help"},stream,stream));
        }
        for (String word:List.of("art-illumina plan","art-illumina run","art-illumina check","art-illumina qv",
                "install_art_illumina.py","same OS and ART executable","SKIP3","FAIL2","NO_RESULT","15879519")) assertTrue(text.toString().contains(word));
    }
}
