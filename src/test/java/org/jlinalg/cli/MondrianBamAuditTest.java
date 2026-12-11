/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import htsjdk.samtools.*;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MondrianBamAuditTest {
    @TempDir Path tmp;
    private Path bam() {
        var header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("1",100));
        var group = new SAMReadGroupRecord("rg");
        group.setSample("sample");
        header.addReadGroup(group);
        header.addComment("CB:A");
        header.addComment("CB:B");
        Path path = tmp.resolve("sample.bam");
        try (var out = new SAMFileWriterFactory().makeBAMWriter(header,true,path.toFile())) {
            var rec = new SAMRecord(header);
            rec.setReadName("pair:CB_B");
            rec.setReferenceName("1"); rec.setAlignmentStart(2); rec.setCigarString("2M");
            rec.setReadString("AA"); rec.setBaseQualityString("II");
            rec.setAttribute("CB","A"); rec.setAttribute("RG","rg");
            out.addAlignment(rec);
        }
        return path;
    }
    private int run(String... args) {
        return MondrianBamAudit.run(args,System.out,System.err);
    }
    @Test void joinsThreeDistinctSourcesWithoutCollapsingDisagreements() throws Exception {
        Path roster = Files.writeString(tmp.resolve("cells.tsv"),"run_accession\tcell_id\treleased_support_rows\nR\tA\t8\nR\tC\t4\n");
        Path output = tmp.resolve("out");
        assertEquals(0,run("bam-audit","--bam",bam().toString(),"--cells",roster.toString(),"--run-accession","R","--out",output.toString()));
        var summary = JsonParser.parseString(Files.readString(output.resolve("products/bam-summary.json"))).getAsJsonObject();
        for (String k : new String[]{"shared_cells","header_only_cells","release_only_cells","tag_name_disagreements","records","with_CB","with_RG"})
            assertEquals(1,summary.get(k).getAsInt(),k);
        assertEquals(2,summary.get("declared_cells").getAsInt());
        assertFalse(Files.exists(output.resolve("WARNINGS.md")) && Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2"));
    }
    @Test void headerOnlyAndTruncatedPrefixAndMissingInput() throws Exception {
        var path = bam();
        assertEquals(0,run("bam-audit","--bam",path.toString(),"--records","0","--out",tmp.resolve("header").toString()));
        assertEquals(2,run("bam-audit","--bam",path.toString(),"--records","2","--prefix","true","--out",tmp.resolve("short").toString()));
        assertFalse(Files.exists(tmp.resolve("short/products")));
        assertTrue(Files.readString(tmp.resolve("short/WARNINGS.md")).contains("prefix ended"));
        assertEquals(3,run("bam-audit","--bam",tmp.resolve("missing.bam").toString(),"--out",tmp.resolve("skip").toString()));
    }
}
