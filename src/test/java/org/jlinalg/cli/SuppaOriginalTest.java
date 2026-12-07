/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SuppaOriginalTest {
    @TempDir Path root;

    @Test void missingRuntimePublishesActionableSkipAndPreservesCompletedDirectory() throws Exception {
        Path out=root.resolve("analysis");
        String[] options={"--gtf","input.gtf","--suppa",root.resolve("missing/suppa.py").toString(),"--out",out.toString()};
        var errors=new ByteArrayOutputStream();
        assertEquals(3,SuppaOriginal.run("original-events",options,System.out,new PrintStream(errors)));
        assertTrue(errors.toString().contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(out.resolve("original")));
        var saved=Files.readAllBytes(out.resolve("manifest.yaml"));
        assertEquals(2,SuppaOriginal.run("original-events",options,System.out,new PrintStream(errors)));
        assertArrayEquals(saved,Files.readAllBytes(out.resolve("manifest.yaml")));
    }

    @Test void outputCheckPreservesOriginalMissingSpellingsAndSampleOnlyHeader() throws Exception {
        Path file=root.resolve("events.psi");
        String values="s1\ts2\none\t0.25\tnan\ntwo\tNA\t1.0\n";
        Files.writeString(file,values);
        var counts=new HashMap<String,Long>();var warnings=new ArrayList<String>();
        SuppaOriginal.validate(file,counts,warnings);
        assertEquals(2L,counts.get("events.psi"));assertTrue(warnings.get(0).contains("2 missing"));
        assertEquals(values,Files.readString(file));
        Files.writeString(file,"s1\ts2\none\t0.5\n");
        assertThrows(IOException.class,()->SuppaOriginal.validate(file,counts,warnings));
        Files.writeString(file,"s1\none\t1.5\n");
        assertThrows(IOException.class,()->SuppaOriginal.validate(file,counts,warnings));
    }

    @Test void selectedEventFamilyWithNoRowsIsExplicit() throws Exception {
        Path file=root.resolve("events_MX_strict.ioe");
        Files.writeString(file,"seqname\tgene_id\tevent_id\talternative_transcripts\ttotal_transcripts\n");
        var warnings=new ArrayList<String>();
        SuppaOriginal.validate(file,new HashMap<>(),warnings);
        assertTrue(warnings.get(0).contains("only its header"));
    }
}
