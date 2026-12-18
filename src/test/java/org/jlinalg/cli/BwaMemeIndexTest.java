/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BwaMemeIndexTest {
    @TempDir Path tmp;
    private static final String BUILD="b".repeat(64);
    private MouseMappingRun run() {
        return new MouseMappingRun(Map.of(),tmp,tmp,tmp,new LinkedHashMap<>(),new ArrayList<>());
    }
    private Path fixture() throws IOException {
        Path dir=Files.createDirectory(tmp.resolve("work"));
        for (String n:BwaMemeIndex.FILES) Files.writeString(dir.resolve(n),"fixture data for "+n);
        Files.writeString(dir.resolve(BwaMemeIndex.SA),"temporary");
        Path dest=Files.createDirectory(tmp.resolve("destination"));
        BwaMemeIndex.save(dir,dest,BUILD);
        assertFalse(Files.exists(dest.resolve(BwaMemeIndex.SA)));
        return dest;
    }
    @Test void keepAllBasesOrRejectBeforeAlignment() throws IOException {
        Path r1=tmp.resolve("first.fastq");
        Path r2=tmp.resolve("second.fastq");
        String record="@r\n"+"A".repeat(301)+"\n+\n"+"I".repeat(301)+"\n";
        Files.writeString(r1,record);
        Files.writeString(r2,record);
        assertEquals(2,((Number)MouseMappingRun.inspectReads(r1,r2).get("original_reads")).intValue());
        Files.writeString(r2,"@r\n"+"A".repeat(302)+"\n+\n"+"I".repeat(302)+"\n");
        assertTrue(assertThrows(IOException.class,()->MouseMappingRun.inspectReads(r1,r2))
                .getMessage().contains("301 bases"));
        assertThrows(IOException.class,()->MouseMappingRun.inspectReads(r2,null));
    }

    @Test void runtimeVersionAndContent() throws IOException {
        Path dest=fixture();
        var job=run();
        assertEquals(dest.resolve("ref.fa"),BwaMemeIndex.load(dest,job,BUILD));
        job.verify();
        assertThrows(IOException.class,()->BwaMemeIndex.load(dest,run(),"a".repeat(64)));
        Files.writeString(dest.resolve("ref.fa.pac"),"modified");
        assertThrows(IOException.class,job::verify);
        assertThrows(IOException.class,()->BwaMemeIndex.load(dest,run(),BUILD));
    }
    @Test void assemblerMissingModel() throws IOException {
        Path dir=Files.createDirectory(tmp.resolve("work"));
        for (String n:BwaMemeIndex.FILES) if (!n.contains("_L2_")) Files.writeString(dir.resolve(n),"payload");
        assertThrows(IOException.class,()->BwaMemeIndex.save(dir,tmp,BUILD));
        assertFalse(Files.exists(tmp.resolve("index.tsv")));
        assertFalse(Files.exists(tmp.resolve("ref.fa")));
    }
    @Test void noReceiptPathSubstitution() throws IOException {
        Path dest=fixture();
        Path tsv=dest.resolve("index.tsv");
        Files.writeString(tsv,Files.readString(tsv).replace("ref.fa.amb","../outside"));
        assertThrows(IOException.class,()->BwaMemeIndex.load(dest,run(),BUILD));
    }
    @Test void missingPayload() throws IOException {
        Path dest=fixture();
        Files.delete(dest.resolve("ref.fa.pos_packed"));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->BwaMemeIndex.load(dest,run(),BUILD));
    }
}
