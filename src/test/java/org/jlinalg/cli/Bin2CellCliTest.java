/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Bin2CellCliTest {
    @TempDir Path root;
    void write(String name,String value) throws Exception {
        try (var f=VisiumInputs.zipped(root.resolve(name))) { f.write(value); }
    }
    @Test void aggregatesRawCountsRetainsUnmatchedGroupsAndOmitsZero() throws Exception {
        write("bins.tsv.gz","barcode\tsample\texpanded_label\tx\ty\nb1\tMal1\t7\t1\t9\nb2\tMal1\t7\t3\t3\nb3\tMal1\t0\t2\t2\nb4\tFem1\tNA\t4\t5\n");
        write("features.tsv.gz","G1\tName\tGene Expression\nG2\tOther\tGene Expression\n");
        write("matrix.mtx.gz","%%MatrixMarket matrix coordinate integer general\n2 4 5\n1 1 2\n1 2 5\n1 3 3\n1 4 4\n2 2 3\n");
        Path out=root.resolve("cells");
        assertEquals(1,Bin2CellCounts.aggregate(root,out));
        try (var m=VisiumInputs.reader(out.resolve("matrix.mtx.gz"))) {
            assertEquals(java.util.List.of("%%MatrixMarket matrix coordinate integer general","2 2 3","1 1 4","1 2 7","2 2 3"),m.lines().toList());
        }
        try (var p=VisiumInputs.reader(out.resolve("cells.tsv.gz"))) {
            assertTrue(p.lines().anyMatch(s->s.equals("Mal1_Cell_7\tMal1\tMale\t2\t2.0\t6.0")));
        }
    }
    @Test void missingPythonIsSkipped() throws Exception {
        String f=Files.writeString(root.resolve("input"),"x").toString();
        Path o=root.resolve("out");
        assertEquals(3,Bin2CellCli.run(new String[]{"--profile","lung","--input",f,"--image",f,"--python",root.resolve("absent").toString(),"--out",o.toString()},System.out,System.err));
        assertTrue(Files.readString(o.resolve("WARNINGS.md")).contains("install.py"));
        assertFalse(Files.exists(o.resolve("results")));
    }
    @Test void adrenalRequiresSampleMap() throws Exception {
        String f=Files.writeString(root.resolve("input"),"x").toString();
        Path o=root.resolve("out");
        assertEquals(2,Bin2CellCli.run(new String[]{"--profile","adrenal","--input",f,"--image",f,"--out",o.toString()},System.out,System.err));
        assertTrue(Files.readString(o.resolve("WARNINGS.md")).contains("sample-map"));
    }
}
