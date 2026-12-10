/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import static org.junit.jupiter.api.Assertions.*;

class MajiqtlThresholdCliTest {
    @TempDir Path root;
    private int run(Path in, String kind, double theta, Path out) {
        var capture = new PrintStream(new ByteArrayOutputStream());
        return MajiqtlThresholdCli.run(new String[]{"--input",in.toString(),"--format",kind,"--threshold",
                Double.toString(theta),"--out",out.toString()},capture,capture);
    }

    @Test void keepsPublishedExpressionDistinctFromCitedTestOnBothSides() throws Exception {
        Path file = root.resolve("effects"), out = root.resolve("adjusted");
        Files.writeString(file,"junction\tvariant\tbeta\tse\nJ\tA\t-3\t1\nJ\tB\t0\t1\n");
        assertEquals(0,run(file,"table",1,out));
        var results = Files.readAllLines(out.resolve("effects.tsv"));
        String[] outside = results.get(1).split("\t"), inside = results.get(2).split("\t");
        assertEquals(0.00269979606326019,Double.parseDouble(outside[8]),1e-15);
        assertEquals(0.0455002638963584,Double.parseDouble(outside[9]),1e-15);
        assertEquals("1.0",outside[10]);
        assertEquals("1.0",inside[9]);
        assertEquals(1.68268949213709,Double.parseDouble(inside[10]),1e-14);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("always at least 1"));
    }

    @Test void zeroThresholdMatchesOrdinaryWaldAndFailedCountFitsAreRetained() throws Exception {
        Path file=root.resolve("assoc"),out=root.resolve("threshold");
        String base = "J chr22 1 2 + 2 0 rs1 chr22 1 1 0.3 -0.2 1 0.2 ";
        Files.writeString(file,base+"1.0\n"+base+"0.0\n");
        assertEquals(0,run(file,"count",0,out));
        var rows=Files.readAllLines(out.resolve("effects.tsv"));
        String[] valid=rows.get(1).split("\t");
        assertEquals(valid[8],valid[9]);
        assertEquals(0.317310507862914,Double.parseDouble(valid[9]),1e-15);
        assertTrue(rows.get(2).contains("upstream_fit_unsuccessful"));
        assertTrue(rows.get(2).endsWith("\tNA\tNA\tNA"));
    }
    @Test void readsTheCombinedCountHeaderAndRejectsKnownPsiOutput() throws Exception {
        Path file=root.resolve("associations.tsv"),out=root.resolve("threshold");
        String header = "junction_id chrom gene_start gene_end strand cis_snps distance variant_id "
                + "variant_chrom variant_start variant_end p_value beta lead se statistic_or_status";
        Files.writeString(file,header.replace(' ','\t')+"\nJ chr22 1 2 + 2 0 rs1 chr22 1 1 0.3 -0.2 1 0.2 1\n");
        assertEquals(0,run(file,"count",0.1,out));
        Files.writeString(root.resolve("settings.tsv"),"key\tvalue\nmode\tpsi\n");
        var error=root.resolve("error");
        assertEquals(2,run(file,"count",0.1,error));
        assertTrue(Files.readString(error.resolve("WARNINGS.md")).contains("PSI fits"));
    }
}
