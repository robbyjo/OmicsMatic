/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PhmGwasTest {
    @TempDir Path temp;

    private List<Map<String,String>> run(String data, Map<String,String> settings) throws Exception {
        Path source = Files.createTempFile(temp,"study",".tsv"), out = Files.createTempDirectory(temp,"out");
        Files.writeString(source,data);
        var options = new HashMap<>(settings);
        options.put("input",source.toString());
        options.putIfAbsent("build","GRCh37");
        PhmGwas.run(options,out,new HashMap<>(),new ArrayList<>());
        try (var rows = PhmTables.open(out.resolve("gwas.tsv"),"variant")) {
            return rows.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    @Test void preservesProtectiveCodingAndSourceSpecificCiConvention() throws Exception {
        String data = "CPTID\tCHR\tPOS\tEA\tNEA\tOR\tOR_U95\tOR_L95\n"
                + "9:15867726_G_GC\t9\t15867726\tg\tgc\t0.984324165203155\t1.01091464523893\t0.958433104877899\n";
        var v = run(data,Map.of("format","go2025")).get(0);
        assertEquals("9:15867726_G_GC",v.get("variant"));
        assertEquals("9:15867726:GC:G",v.get("other_effect_id"));
        double b = Math.log(.984324165203155);
        assertEquals(b,Double.parseDouble(v.get("beta")),1e-14);
        assertEquals(Math.abs(Math.log(1.01091464523893)-Math.abs(b))/1.96,Double.parseDouble(v.get("se")),1e-14);
        var alt = run(data,Map.of("format","go2025","se-method","ci-width")).get(0);
        assertEquals(Math.log(1.01091464523893/.958433104877899)/3.92,Double.parseDouble(alt.get("se")),1e-14);
        assertThrows(IOException.class,() -> run(data,Map.of("format","go2025","build","GRCh38")));
    }

    @Test void sortsRowsStablyAndAuditsInvalidEffects() throws Exception {
        String text = "Chromosome\tPosition\tSNPID\tEffectAllele\tAlternateAllele\tEffectSize.Beta\tPvalue\n"
                + "10\t44\tfirst\ta\tg\t1\t0.05\n2\t7\tbad\tg\ta\t0\t1\n"
                + "2\t7\tsecond\tg\ta\t-1\t0.05\n2\t7\tthird\tt\tc\t-2\t0.05\n";
        var rows=run(text,Map.of("format","boer2021","sort","true","invalid","skip"));
        assertEquals(List.of("second","third","first"),rows.stream().map(r -> r.get("variant")).toList());
        assertEquals(1/1.959963984540054,Double.parseDouble(rows.get(0).get("se")),1e-13);
        assertThrows(IOException.class,() -> run(text,Map.of("format","boer2021","invalid","skip")));
        assertThrows(IOException.class,() -> run(text,Map.of("format","boer2021","sort","true")));
    }

    @Test void directStandardErrorKeepsZeroBetaAndDeclaredCoordinates() throws Exception {
        String text="chrom\tpos\tvariant\tother_allele\teffect_allele\tbeta\tse\nchr1\t5\trs123\tc\tg\t0\t0.52\n";
        var row=run(text,Map.of("format","canonical","build","GRCh38")).get(0);
        assertEquals("0.0",row.get("beta")); assertEquals("0.52",row.get("se")); assertEquals("1",row.get("chrom"));
        assertThrows(IOException.class,() -> run(text,Map.of("format","canonical","se-method","upstream-ci")));
    }

    @Test void requiresPositiveConventionalOddsAndAlleles() {
        String head="CHR\tPOS\tCPTID\tEA\tNEA\tOR\tOR_U95\n";
        for(String row:List.of("1\t1\tname\tc\tg\t-1.1\t1.2","1\t1\tname\tc\tC\t1.1\t1.2",
                "1\t1\tname\tc\tg\t1\t1","1\t1\tname\t.\tg\t1.1\t1.2",
                "X\t1\tname\tc\tg\t1.1\t1.2"))
            assertThrows(IOException.class,() -> run(head+row+"\n",Map.of("format","go2025")));
    }
}
