/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class BwaMem2NucleotidesTest {
    byte[] raw(String text){return text.getBytes(StandardCharsets.UTF_8);}
    @Test void all256CodesMatchTheWholePinnedOriginalBntseqTable()throws Exception {
        byte[] resource;try(var input=getClass().getResourceAsStream("/org/jlinalg/omics/bwa-mem2/PROFILES.json")){assertNotNull(input);resource=input.readAllBytes();}
        assertEquals("6b78804a3f874e14fb8b695226934afba38030545c0fecd242e3e356dd7b90c7",NextflowFiles.sha(resource));
        var profile=NextflowFiles.object(NextflowParameters.parse(NextflowFiles.utf8(resource),100000,100000));var table=NextflowFiles.list(profile.get("nt4_table"));assertEquals(256,table.size());
        for(int i=0;i<256;i++)assertEquals(NextflowFiles.integer(table.get(i),0,5),BwaMem2Nucleotides.nt4(i),"original byte "+i);
    }
    @Test void originalNameProjectionTrimsAnyTerminalDigitWithoutChangingHeaderBytes()throws Exception {
        for(String suffix:List.of("0","1","2","3","9")){byte[] header=raw("@réad/"+suffix+" original comment");byte[] before=header.clone();assertEquals("réad",BwaMem2Nucleotides.sourceName(header));assertArrayEquals(before,header);}
        assertEquals("/1",BwaMem2Nucleotides.sourceName(raw("@/1")));assertEquals("read/X",BwaMem2Nucleotides.sourceName(raw("@read/X comment")));assertEquals("read",BwaMem2Nucleotides.sourceName(raw("@read\tcomment")));
    }
    @Test void sourceDNAProjectionPreservesUnknownAsNAndNeverRepairsTheOriginal()throws Exception {
        byte[] original=raw("acgtNnRrYyUuXx"),before=original.clone();assertEquals("ACGTNNNNNNNNNN",BwaMem2Nucleotides.samSequence(original));assertArrayEquals(before,original);
        assertEquals("NACGT",BwaMem2Nucleotides.reverseComplement("ACGTN"));assertEquals(5,BwaMem2Nucleotides.nt4('-'));assertThrows(IOException.class,()->BwaMem2Nucleotides.samSequence(raw("AC-GT")));
    }
    @Test void invalidNamesAndUnsignedTableCoordinatesFailWithoutRepair() {
        for(String text:List.of("@","@ no-name","read","@a\0b"))assertThrows(IOException.class,()->BwaMem2Nucleotides.sourceName(raw(text)));
        assertThrows(IllegalArgumentException.class,()->BwaMem2Nucleotides.nt4(-1));assertThrows(IllegalArgumentException.class,()->BwaMem2Nucleotides.nt4(256));
    }
}
