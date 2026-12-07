/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class EwceCliTest {
    @TempDir Path temp;
    static final String HEADER="CellType\tannotLevel\tp\tfold_change\tsd_from_mean\tq\n";
    static final String ROW="Astrocyte\t2\t0.01\t2.5\t1.75\t0.02\n";
    @Test void readsOriginalHitStatisticsWithOrWithoutCorrection() throws Exception {
        Path table=Files.writeString(temp.resolve("stats"),HEADER+ROW);
        var w=new ArrayList<String>();
        assertEquals(1,EwceOriginalResults.inspect(table,2,"BH",w));
        assertTrue(w.isEmpty());
        Files.writeString(table, "CellType\tannotLevel\tp\tfold_change\tsd_from_mean\nA\t1\t1\t.5\t-2\n");
        assertEquals(1,EwceOriginalResults.inspect(table,1,"null",w));
        assertThrows(IOException.class,()->EwceOriginalResults.inspect(table,1,"BH",w));
    }
    @Test void zeroTailsAndDegenerateNullVarianceRemainVisible() throws Exception {
        Path table=Files.writeString(temp.resolve("stats"),HEADER+ROW+"Microglia\t2\t0\tInf\tNA\t0\n");
        var w=new ArrayList<String>();
        assertEquals(2,EwceOriginalResults.inspect(table,2,"BH",w));assertEquals(2,w.size());
        assertTrue(Files.readString(table).contains("Inf\tNA"));
    }
    @Test void invalidProbabilitiesDuplicatesAndWrongLevelFail() throws Exception {
        Path table=temp.resolve("stats");
        for(String bad:List.of(HEADER,HEADER+ROW+ROW,HEADER+ROW.replace("0.01","-0.1"),
                HEADER+ROW.replace("0.02","1.2"),HEADER+ROW.replace("0.01","NA"),
                HEADER+ROW.replace("\t2\t","\t1\t"),HEADER+ROW.replace("1.75","BROKEN"))) {
            Files.writeString(table,bad);
            assertThrows(IOException.class,()->EwceOriginalResults.inspect(table,2,"BH",new ArrayList<>()));
        }
    }
    @Test void absentInputSkipsWithDurableActionableStatus() throws Exception {
        var buf=new ByteArrayOutputStream();var stream=new PrintStream(buf);
        Path dest=temp.resolve("run");
        assertEquals(3,EwceCli.run(new String[]{"run","--ctd",temp.resolve("absent.rds").toString(),"--hits","hits.tsv","--out",dest.toString()},stream,stream));
        assertTrue(buf.toString().contains("SKIP3"));assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(dest.resolve("results.tsv")));
    }
    @Test void rejectsWrongControlsAndPreservesAnExistingOutput() throws Exception {
        var buf=new ByteArrayOutputStream();var stream=new PrintStream(buf);
        Path dest=temp.resolve("run");
        assertEquals(2,EwceCli.run(new String[]{"run","--genes-species","mouse","--gene-size-control","true","--out",dest.toString()},stream,stream));
        String warning=Files.readString(dest.resolve("WARNINGS.md"));assertTrue(warning.contains("requires --genes-species human"));
        assertEquals(2,EwceCli.run(new String[]{"run","--out",dest.toString()},stream,stream));
        assertEquals(warning,Files.readString(dest.resolve("WARNINGS.md")));
    }
    @Test void publicHelpIncludesNativeAndOriginalCalls() {
        var buf=new ByteArrayOutputStream();var stream=new PrintStream(buf);
        assertEquals(0,EwceCli.run(new String[]{"--help"},stream,stream));
        assertTrue(buf.toString().contains("ewce run"));assertTrue(buf.toString().contains("ewce enrich"));
    }
}
