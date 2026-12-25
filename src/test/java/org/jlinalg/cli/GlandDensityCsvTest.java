/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GlandDensityCsvTest {
    @TempDir Path dir;
    private static final String DATA = """
            image_name,roi_id,Text,area_um2,counts_CD3+ CD4- CD8- TCRgd-,counts_CD3+ CD4+ TCRgd- CD8-,counts_CD3+ CD8+ TCRgd- CD4-,counts_CD3+ TCRgd+ CD4- CD8-,counts_NA
            "one, two",7,control_region1,2,1,2,3,4,5
            "one, two",8,MUC6_region1,4,5,0,0,0,2
            """;

    private Map<GlandMeasurements.Id,GlandMeasurements.Entry> read(String csv) throws IOException {
        return GlandMeasurements.read(Files.writeString(dir.resolve("regions.csv"),csv),"r046");
    }

    @Test void quotedNamesLiteralNaAndTwoDifferentTotals() throws IOException {
        var records=read(DATA);
        var a=records.get(new GlandMeasurements.Id("one, two","7"));
        var b=records.get(new GlandMeasurements.Id("one, two","8"));
        assertTrue(a.control());
        assertFalse(b.control());
        assertEquals(7,a.counts().size());
        assertEquals(5L,a.counts().get("NA"));
        assertEquals(15L,a.counts().get("cell_all"));
        assertEquals(9L,a.counts().get("Tcell_all"));
        assertEquals(7L,b.counts().get("cell_all"));
        assertEquals(0L,b.counts().get("Tcell_all"));
    }

    @Test void rejectAmbiguousPanelsAndRois() {
        assertThrows(IOException.class,()->read(DATA.replace("counts_NA","counts_extra")));
        assertThrows(IOException.class,()->read(DATA.replace("MUC6_region1","other")));
        assertThrows(IOException.class,()->read(DATA.replace(",8,",",7,")));
        assertThrows(IOException.class,()->read(DATA.replace(",4,5,",",NaN,5,")));
        assertThrows(IOException.class,()->read(DATA.replace(",4,5,",",4,1.1,")));
    }
}
