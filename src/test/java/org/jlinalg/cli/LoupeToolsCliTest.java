/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LoupeToolsCliTest {
    @TempDir Path dir;
    private Path positions() throws Exception {
        Path p=dir.resolve("positions.csv");
        Files.writeString(p,"A,1,0,0,0,0\nB,0,0,2,0,10\nC,1,1,1,10,0\n");return p;
    }
    private Path edits(String source,String actions) throws Exception {
        Path p=dir.resolve("edits.json");
        Files.writeString(p,"{\"format\":\""+LoupeSelection.FORMAT+"\",\"source\":\""+source+"\",\"actions\":"+actions+"}");return p;
    }
    @Test void appliesOrderedShapesAndExportsOnlyAssignedTissueBarcodes() throws Exception {
        var s=new LoupeSelection(positions(),null,null,2,"test");
        s.apply(edits(s.source,"""
                [{"kind":"polygon","op":"include","points":[[0,0],[10,0],[0,10]]},
                 {"kind":"circle","op":"region","center":[0,0],"radius":10,"label":"core,1"},
                 {"kind":"spots","op":"exclude","barcodes":["C"]}]
                """));
        assertEquals(2,s.write(dir));
        assertEquals("Barcode,Region\nA,\"core,1\"\nB,\"core,1\"\n",Files.readString(dir.resolve("barcode-regions.csv")));
        assertArrayEquals(new boolean[]{true,true,false},s.tissue);
    }
    @Test void wrongSourceAndUnsupportedHdWithholdOutputs() throws Exception {
        Path p=positions(),e=edits("wrong","[]");Path out=dir.resolve("out");
        assertEquals(2,LoupeToolsCli.run(new String[]{"--method","apply","--positions",p.toString(),"--edits",e.toString(),"--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("results")));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("different inputs"));
        Path a=dir.resolve("hd.json");Files.writeString(a,"{\"oligo\":\"/w==\",\"hd_slide_info\":{}}");
        assertThrows(java.io.IOException.class,()->new LoupeAlignment(a));
    }
    @Test void rejectsUnknownBarcodeOrDuplicateArrayGrid() throws Exception {
        var p=positions();var s=new LoupeSelection(p,null,null,2,"test");
        assertThrows(java.io.IOException.class,()->s.apply(edits(s.source,"[{\"op\":\"include\",\"kind\":\"spots\",\"barcodes\":[\"D\"]}]")));
        Files.writeString(p,"A,1,0,0,0,0\nB,1,0,0,0,0\n");
        assertThrows(java.io.IOException.class,()->new LoupeSelection(p,null,null,2,"test"));
    }
}
