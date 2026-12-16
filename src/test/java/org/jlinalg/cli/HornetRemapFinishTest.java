/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HornetRemapFinishTest {
    @TempDir Path work;
    @Test void mergesDistinctReadGroupsAndWritesAQueryableIndex() throws Exception {
        String h=HornetRemapFilterTest.HEADER;
        Path a=Files.writeString(work.resolve("keep.sam"),h+"@RG\tID:a\tSM:A\n"+
                HornetRemapFilterTest.row("later",0,"chrA",21,"5M").stripTrailing()+"\tRG:Z:a\n");
        Path b=Files.writeString(work.resolve("rescued.sam"),h+"@RG\tID:a\tSM:B\n"+
                HornetRemapFilterTest.row("early",0,"chrA",1,"5M").stripTrailing()+"\tRG:Z:a\n");
        Path out=Files.createDirectory(work.resolve("result"));
        HornetRemapFinish.run(Map.of("keep",a.toString(),"remap-keep",b.toString()),out,new HashMap<>(),new ArrayList<>());
        try (var reader=SamReaderFactory.makeDefault().open(out.resolve("unbiased.bam"))) {
            assertTrue(reader.hasIndex());
            var samples=new ArrayList<String>();var names=new ArrayList<String>();
            try(var it=reader.iterator()) {
                it.forEachRemaining(r->{samples.add(r.getReadGroup().getSample());names.add(r.getReadName());});
            }
            assertEquals(List.of("early","later"),names);
            assertEquals(List.of("B","A"),samples);
            try(var hits=reader.queryOverlapping("chrA",2,2)) {
                assertEquals("early",hits.next().getReadName());assertFalse(hits.hasNext());
            }
        }
    }
    @Test void rejectsUsingTheSameStreamTwice() throws Exception {
        Path a=Files.writeString(work.resolve("keep.sam"),HornetRemapFilterTest.HEADER);
        assertTrue(assertThrows(IOException.class,()->HornetRemapFinish.run(Map.of("keep",a.toString(),"remap-keep",a.toString()),
                work,new HashMap<>(),new ArrayList<>())).getMessage().contains("two distinct"));
    }
}
