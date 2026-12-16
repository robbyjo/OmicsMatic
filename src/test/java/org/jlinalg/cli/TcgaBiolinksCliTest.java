/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TcgaBiolinksCliTest {
    @TempDir Path temp;
    private static final String ID = "00000000-0000-0000-0000-000000000012";
    private static final String HASH = "900150983cd24fb0d6963f7d28e17f72";
    private static final String HIT = """
            {"file_id":"00000000-0000-0000-0000-000000000012","file_name":"test.tsv","file_size":3,
            "state":"released","md5sum":"900150983cd24fb0d6963f7d28e17f72",
            "data_category":"Transcriptome Profiling","data_type":"Gene Expression Quantification",
            "analysis":{"workflow_type":"STAR - Counts"},"experimental_strategy":"RNA-Seq","access":"open",
            "cases":[{"project":{"project_id":"TCGA-COAD"},"samples":[{"sample_type":"Primary Tumor"}]}]}
            """;
    private static final String RESPONSE = "{\"warnings\":{},\"data\":{\"pagination\":{\"from\":0,\"count\":1,\"total\":1},\"hits\":[" + HIT + "]}}";

    private int run(Path p) {
        var err = new ByteArrayOutputStream();
        int status = TcgaBiolinksCli.run(new String[]{"manifest","--response",p.toString(),"--out",temp.resolve("out").toString()},
                System.out,new PrintStream(err));
        if (status != 0) assertTrue(err.toString().contains(status == 2 ? "FAIL2" : "SKIP3"));
        return status;
    }

    @Test void localManifestAndSelection() throws Exception {
        assertEquals(0,run(Files.writeString(temp.resolve("response.json"),RESPONSE)));
        var manifest = temp.resolve("out/manifest.tsv");
        var row = TcgaBiolinksCli.select(manifest, ID).get(0);
        assertEquals(3,row.size());
        assertEquals(ID,row.id());
        assertEquals(HASH,row.md5());
        assertEquals("id\tfilename\tmd5\tsize\tstate",Files.readAllLines(manifest).get(0));
        assertTrue(Files.readString(temp.resolve("out/samples.tsv")).contains("Primary Tumor"));
        assertThrows(IOException.class,()->TcgaBiolinksCli.select(manifest,"other"));
        assertEquals(1,TcgaBiolinksCli.select(manifest,"all").size());
    }

    @Test void fileIntegrity() throws Exception {
        var entry = TcgaBiolinksCli.parse(RESPONSE).get(ID).entry();
        TcgaBiolinksCli.verify(entry,new byte[]{97,98,99});
        assertThrows(IOException.class,()->TcgaBiolinksCli.verify(entry,new byte[]{98,98,99}));
        assertThrows(IOException.class,()->TcgaBiolinksCli.verify(entry,new byte[]{97,98}));
    }
    @Test void incompletePage() {
        assertThrows(IOException.class,()->TcgaBiolinksCli.parse(RESPONSE.replace("\"total\":1","\"total\":3")));
    }
    @Test void rejectOtherSources() {
        for (String match : new String[]{"TCGA-COAD","STAR - Counts","RNA-Seq","Gene Expression Quantification","open","released"})
            assertThrows(IOException.class,()->TcgaBiolinksCli.parse(RESPONSE.replace(match,"other")));
    }
    @Test void duplicate() {
        String dup = RESPONSE.replace(HIT,HIT+","+HIT).replace("\":1","\":2");
        assertThrows(IOException.class,()->TcgaBiolinksCli.parse(dup));
    }
    @Test void unsafeNames() {
        assertThrows(IOException.class,()->TcgaBiolinksCli.parse(RESPONSE.replace("test.tsv","../test.tsv")));
        assertThrows(IOException.class,()->TcgaBiolinksCli.parse(RESPONSE.replace(ID,"invalid")));
    }
    @Test void missing() {
        assertEquals(3,run(temp.resolve("absent")));
        assertFalse(Files.exists(temp.resolve("out/manifest.tsv")));
    }
    @Test void invalid() throws Exception {
        assertEquals(2,run(Files.writeString(temp.resolve("bad.json"),"{")));
        assertFalse(Files.exists(temp.resolve("out/gdc-files.json")));
    }
    @Test void fixedEndpoint() {
        assertEquals("api.gdc.cancer.gov",TcgaBiolinksCli.query().getHost());
        assertTrue(TcgaBiolinksCli.query().getQuery().contains("TCGA-COAD"));
    }
}
