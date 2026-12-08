/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.util.*;
import java.io.IOException;
import static org.junit.jupiter.api.Assertions.*;

final class StarFusionCarriersTest {
    @TempDir Path dir;
    private static final String HEADER = "#FusionName\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\n";
    private Path put(String name,String body) throws IOException {
        return Files.writeString(dir.resolve(name), body);
    }
    private void run(String associations, String assays) throws Exception {
        var opts = Map.of("associations",put("genes","variant_id\tmisexpressed_gene\tsample\n"+associations).toString(),
                          "assays",put("manifest","sample\tstage\tstatus\tfile\n"+assays).toString());
        StarFusionCarriers.run(opts,dir,new LinkedHashMap<>(),new ArrayList<>());
    }
    @Test void sourceKeysPreservePartialEventsAndMissingAssays() throws Exception {
        String a = "first\tA^ENSG123.1\tb1\tB\tb2\n", b = "second\tA^ENSG123.1\tb3\tC\tb4\n";
        put("s1", HEADER+a+a+b+"ignored\tX\tb5\tA^ENSG123.1\tb6\n");
        put("s2", HEADER+a);
        put("zero", HEADER);
        run("v\tENSG123\ts1\nv\tENSG123\ts2\nw\tENSG123\ts1\nz\tENSG123\ts3\nmissing\tENSG123\ts1\nmissing\tENSG123\ts4\n",
            "s1\tdiscovery\tcomplete\ts1\ns2\tdiscovery\tcomplete\ts2\ns3\tdiscovery\tcomplete\tzero\n"+
            "s1\tvalidation\tcomplete\ts1\ns2\tvalidation\tcomplete\ts2\ns4\tdiscovery\tnot_run\t\n");
        String events=Files.readString(dir.resolve("events.tsv"));
        assertTrue(events.contains("discovery\tv\tsecond\tb3\tb4\t2\t2\t1\tobserved_absence\ttrue"));
        assertTrue(events.contains("validation\tv\tsecond\tb3\tb4\t2\t2\t1\tobserved_absence\ttrue"));
        assertTrue(events.contains("discovery\tmissing\tfirst\tb1\tb2\t2\t1\t1\tincomplete_assays\ttrue"));
        assertTrue(events.contains("validation\tmissing\tfirst\tb1\tb2\t2\t1\t1\tincomplete_assays\tfalse"));
        assertFalse(events.contains("ignored"));
        String variants=Files.readString(dir.resolve("variants.tsv"));
        assertTrue(variants.contains("discovery\tz\t1\t1\t0\t0\tno_fully_supported_event"));
        assertTrue(variants.contains("validation\tz\t1\t0\t0\t0\tincomplete_assays"));
    }
    @Test void rightOnlyAndHeaderValidation() throws Exception {
        put("s", HEADER+"A--B\tA\tb1\tB^ENSG999\tb2\n");
        run("v\tENSG999\tx\n","x\tdiscovery\tcomplete\ts\n");
        assertTrue(Files.readString(dir.resolve("events.tsv")).contains("all_carriers_supported\ttrue"));
        assertThrows(IOException.class,()->run("v\tENSG999\tx\n","x\tdiscovery\tcomplete\ts\nx\tdiscovery\tnot_run\t\n"));
        assertThrows(IOException.class,()->run("v\tENSG999\tx\n","x\tvalidation\tcomplete\t\n"));
    }
}
