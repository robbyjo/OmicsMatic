/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.PrintStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PyCisTargetMapTest {
    @TempDir Path dir;
    private int map(Path regions,Path bed,Path out,double fraction) {
        var sink=new PrintStream(OutputStream.nullOutputStream());
        return PyCisTargetMap.run(new String[]{"map","--regions",regions.toString(),"--database",bed.toString(),
                "--out",out.toString(),"--fraction",String.valueOf(fraction)},sink,sink);
    }
    @Test void strictEitherDirectionAndNoBoundaryContact() throws Exception {
        var regions=Files.writeString(dir.resolve("regions.tsv"),"collection\tset\tchrom\tstart\tend\n"
                +"Topics\t1\tchr1\t0\t10\nDARs\t1\tchr1\t0\t10\nTopics\t1\tchrX\t2\t5\n");
        // [6,16) overlaps 4/10 in both directions; [8,10) lies entirely within the query.
        var db=Files.writeString(dir.resolve("db.bed"),"chr1\t6\t16\nchr1\t8\t10\nchr1\t10\t12\n");
        var out=dir.resolve("out");
        assertEquals(0,map(regions,db,out,0.4));
        assertEquals(List.of("collection\tset\tinput_rows\tmapped_rows\tunmapped_rows\tmapping_pairs",
                "Topics\t1\t2\t1\t1\t1","DARs\t1\t1\t1\t0\t1"), Files.readAllLines(out.resolve("products/sets.tsv")));
        var mapped=Files.readAllLines(out.resolve("products/mappings.tsv"));
        assertEquals(3,mapped.size());
        assertTrue(mapped.get(1).contains("\tchr1:8-10\t2\t0.2\t1.0"));
        assertEquals(List.of("collection\tset\tinput_row\ttarget_region","Topics\t1\t3\tchrX:2-5"),
                Files.readAllLines(out.resolve("products/unmapped.tsv")));
        assertEquals(2,map(regions,db,out,0.4));
        assertEquals(0,map(regions,db,dir.resolve("strict"),1.0));
        assertEquals(1,Files.readAllLines(dir.resolve("strict/products/mappings.tsv")).size());
    }
    @Test void validationAndMissingInputLeaveOnlyDiagnostics() throws Exception {
        var regions=Files.writeString(dir.resolve("sets.tsv"),"collection\tset\tchrom\tstart\tend\nX\tA\tchr1\t3\t4\n");
        Path db=dir.resolve("none.bed");
        assertEquals(3,map(regions,db,dir.resolve("skip"),0.4));
        Files.writeString(db,"chr1\t0\t5\nchr1\t0\t5\n");
        assertEquals(2,map(regions,db,dir.resolve("dup"),0.4));
        assertFalse(Files.exists(dir.resolve("dup/products")));
        assertTrue(Files.readString(dir.resolve("dup/WARNINGS.md")).contains("Duplicate database coordinate"));
        assertEquals(2,map(regions,db,dir.resolve("bad"),Double.NaN));
    }
}
