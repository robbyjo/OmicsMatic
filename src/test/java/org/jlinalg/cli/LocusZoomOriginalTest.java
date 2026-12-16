/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class LocusZoomOriginalTest {
    @TempDir Path temp;
    private int run(String text,String... changes) throws Exception {
        Path table=temp.resolve("association.tsv"),db=temp.resolve("test.db");
        Files.writeString(table,"MarkerName\tP-value\n"+text);
        Files.writeString(db,"SQLite format 3\0");
        var opts=new LinkedHashMap<>(Map.of("input",table.toString(),"database",db.toString(),"build","hg19",
                "region","chr1:1-100","lead","rs1","executable",temp.resolve("absent").toString(),"out",temp.resolve("result").toString()));
        for(int i=0;i<changes.length;i+=2) opts.put(changes[i],changes[i+1]);
        List<String> args=new ArrayList<>();
        opts.forEach((k,v)->{args.add("--"+k);args.add(v);});
        try(var sink=new PrintStream(new ByteArrayOutputStream())) {
            return LocusZoomOriginal.run(args.toArray(String[]::new),sink,sink);
        }
    }
    @Test void missingInstallSkipsIncludingExtremelySmallValidP() throws Exception {
        assertEquals(3,run("rs1\t1e-500\n")); assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("--executable"));
        assertFalse(Files.exists(temp.resolve("result/locus.pdf")));
    }
    @Test void plainZeroRequiresPreservingTheOriginalScale() throws Exception {
        assertEquals(2,run("rs1\t0\n")); assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("raw P"));
    }
    @Test void exactLeadInLdRequired() throws Exception {
        Path ld=temp.resolve("ld.tsv");
        Files.writeString(ld,"snp1 snp2 dprime rsquare\nrs10 rs2 1 0.9\n");
        assertEquals(2,run("rs1\t0.1\n","ld",ld.toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("exact requested lead"));
    }
    @Test void syntheticMarkerCannotReachOriginalSqlOrShell() throws Exception {
        assertEquals(2,run("rs1'\t0.1\n"));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("Invalid marker"));
    }
    @Test void retainsCommaSuffixedPublicMarkerInAssociationAndLd() throws Exception {
        Path ld=temp.resolve("ld.tsv");
        Files.writeString(ld,"snp1 snp2 dprime rsquare\nrs1 rs35175190,1 0.85 0.55\n");
        assertEquals(3,run("rs35175190,1\t0.57\n","ld",ld.toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("--executable"));
    }
    @Test void coordinateLeadMustBeInsideOpenInterval() throws Exception {
        assertEquals(2,run("rs1\t0.1\n","lead","chr1:100"));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("inside the requested region"));
    }
    @Test void existingDirectoryPreserved() throws Exception {
        Path out=Files.createDirectory(temp.resolve("result"));
        Files.writeString(out.resolve("input.txt"),"preserve");
        assertEquals(2,run("rs1\t0.1\n")); assertEquals("preserve",Files.readString(out.resolve("input.txt")));
    }
}
