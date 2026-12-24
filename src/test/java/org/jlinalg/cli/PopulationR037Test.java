/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PopulationR037Test {
    @TempDir Path dir;

    private static Map<String,String> row(String id, String afr, String nfe) {
        var r = new HashMap<>(Map.of("A","070.2","B","Test trait","C",id,"D","chr2","E","120",
                "F","GT","G","G","H","5.7299999999999997E-2"));
        if (afr != null) r.put("N",afr);
        r.put("O","0.98");
        r.put("P","0.5"); // EAS is outside the four-population rule.
        r.put("Q","0.004");
        if (nfe != null) r.put("R",nfe);
        r.put("S","0.5"); // Finnish is also outside that rule.
        return r;
    }

    @Test void strictMinorCutoffsSparseCellsAndRawNumbers() throws Exception {
        var meta = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        PopulationR037.audit(List.of(row("x","0.951","0.991"),row("y","0.950","0.01"),
                row("z",null,"0"),row("w","0.1",null)),dir,meta,warnings);
        assertEquals(1,meta.get("r037_four_below_005"));
        assertEquals(2,meta.get("r037_nfe_below_001"));
        assertEquals(1,meta.get("r037_nfe_displayed_zero"));
        assertEquals(2,meta.get("r037_four_unresolved"));
        assertEquals(1,meta.get("r037_nfe_unresolved"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("UNRESOLVED")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("displayed zero")));
        try (var parser = AnalysisFileSupport.open(dir.resolve("published.tsv"), "source_row","id")) {
            var data = parser.getRecords();
            assertEquals(4,data.size());
            var x = data.get(0);
            assertEquals("4",x.get("source_row"));
            assertEquals("070.2",x.get("phecode"));
            assertEquals("GT",x.get("nea"));
            assertEquals("G",x.get("ea"));
            assertEquals("5.7299999999999997E-2",x.get("tpmi_eaf_raw"));
            assertEquals("0.057",x.get("tpmi_eaf"));
            assertEquals("0.049",x.get("afr_maf"));
            assertEquals("0.009",x.get("nfe_maf"));
            assertEquals(List.of("YES","NO","UNRESOLVED","UNRESOLVED"),
                    data.stream().map(r -> r.get("four_maf_lt_005")).toList());
            assertEquals(List.of("YES","NO","YES","UNRESOLVED"),
                    data.stream().map(r -> r.get("nfe_maf_lt_001")).toList());
            assertEquals("NA",data.get(2).get("afr_af"));
            assertEquals("0.000",data.get(2).get("nfe_af"));
            assertEquals("NA",data.get(3).get("nfe_maf"));
        }
    }

    @Test void matchingAggregateCountsDoNotProveRowIdentity() throws Exception {
        var rows = new ArrayList<Map<String,String>>();
        for (int i = 0; i < 92; i++) rows.add(row("s"+i, i < 30 ? "0.04" : "0.05", i < 33 ? "0.009" : "0.01"));
        for (int i = 92; i < 95; i++) rows.add(row("s"+i,null,null));
        PopulationR037.audit(rows,dir,new HashMap<>(),new ArrayList<>());
        assertEquals(List.of("criterion\trows\tassessed\tyes\tno\tunresolved\tpaper_count\tagreement",
                "four_maf_lt_005\t95\t92\t30\t62\t3\t30\tMATCH",
                "nfe_maf_lt_001\t95\t92\t33\t59\t3\t33\tMATCH"), Files.readAllLines(dir.resolve("summary.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","1.01","-0.001","NA"})
    void invalidFrequencyIsNotMissing(String raw) {
        assertThrows(IOException.class, () -> PopulationR037.audit(List.of(row("x",raw,"0")),dir,
                new HashMap<>(),new ArrayList<>()));
    }

    @Test void repeatedIdsAreNotCountedTwice() {
        var record = row("same","0.00","0");
        assertThrows(IOException.class, () -> PopulationR037.audit(List.of(record,record),dir,
                new HashMap<>(),new ArrayList<>()));
    }

    @Test void modifiedWorkbookRejectedBeforeOpeningOrPublishing() throws Exception {
        var pin = AnalysisFileSupport.Pin.read(Files.writeString(dir.resolve("source.xlsx"),"modified"));
        var e = assertThrows(IOException.class, () -> PopulationR037.run(pin,dir,new HashMap<>(),new ArrayList<>()));
        assertTrue(e.getMessage().contains("SHA-256"));
        assertFalse(Files.exists(dir.resolve("published.tsv")));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
    }
}
