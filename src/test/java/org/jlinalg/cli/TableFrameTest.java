/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TableFrameTest {
    @TempDir Path tmp;

    @Test void preservesTextWhitespaceAndQuoting() throws Exception {
        var names=List.of("ID","Group","Text");
        var rows=List.of(List.of(" 0002 "," #A ","\nv\t\"b\""),List.of("09","","NA"));
        TableFrame.write(tmp,names,rows);
        assertEquals(new TableFrame(names,rows),TableFrame.read(tmp.resolve("table.tsv")));
        assertTrue(TableFrame.missing("NA"));
        assertFalse(TableFrame.missing(""));
        assertFalse(TableFrame.missing("na"));
    }

    @Test void emptyResultRetainsHeader() throws Exception {
        TableFrame.write(tmp,List.of("value"),List.of());
        assertEquals(List.of(),TableFrame.read(tmp.resolve("table.tsv")).rows());
    }

    @Test void strictColumnLists() throws Exception {
        assertEquals(List.of("a","b"),TableFrame.columns("a, b"));
        for (String s:List.of(",","a,a","b,","x,\t","x\nx,y"))
            assertThrows(IOException.class,()->TableFrame.columns(s));
        assertThrows(IOException.class,()->new TableFrame(List.of("c"),List.of()).index("missing"));
    }
}
