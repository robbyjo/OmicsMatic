/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CellOracleCliTest {
    @TempDir Path dir;
    private static final String HEADER="condition\tcell\tcluster\tx\ty\tpseudotime\tdx\tdy\trx\try\n";

    private Path call(int rc,String... args) throws Exception {
        Path dest=dir.resolve(UUID.randomUUID().toString());
        var cmd=new ArrayList<>(Arrays.asList(args));
        cmd.addAll(List.of("--out",dest.toString()));
        var buf=new ByteArrayOutputStream();
        var log=new PrintStream(buf);
        assertEquals(rc,CellOracleCli.run(cmd.toArray(String[]::new),log,log),buf::toString);
        assertTrue(Files.isRegularFile(dest.resolve("manifest.yaml")));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+rc));
        assertFalse(Files.exists(dest.resolve("run")));
        if (rc!=0) {
            String marker=rc==2?"FAIL2":"SKIP3";
            assertTrue(buf.toString().contains(marker) && Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            for (String file:List.of("scores.tsv","cluster-stats.tsv","grid.tsv","row-stats.tsv","selected-z.tsv"))
                assertFalse(Files.exists(dest.resolve(file)));
        }
        return dest;
    }

    private String block(String condition,int n) {
        var v=new StringBuilder();
        var rnd=new Random(137);
        for (int i=0;i<n;i++) {
            double x=rnd.nextDouble(),y=rnd.nextDouble();
            v.append(condition+"\tc"+i+"\tgroup\t"+x+"\t"+y+"\t"+x+"\t1\t0\t-1\t0\n");
        }
        return v.toString();
    }

    @Test void suppliedFieldsAndTableRoundTrip() throws Exception {
        Path p=Files.writeString(dir.resolve("in"),HEADER+block("a_KO",60)+block("a_OE",60));
        var dest=call(0,"score","--cells",p.toString(),"--details","true");
        var stats=Files.readAllLines(dest.resolve("cluster-stats.tsv"));
        assertEquals(3,stats.size());
        String[] f=stats.get(1).split("\t");
        assertTrue(Double.parseDouble(f[4])>0);
        assertEquals(Double.parseDouble(f[4]),-Double.parseDouble(f[5]),1e-14);
        assertEquals(1+2*Integer.parseInt(f[3]),Files.readAllLines(dest.resolve("grid.tsv")).size());
        var summary=call(0,"summarize","--scores",dest.resolve("scores.tsv").toString());
        assertEquals(3,Files.readAllLines(summary.resolve("row-stats.tsv")).size());
    }

    @Test void sparseGroups() throws Exception {
        Path p=Files.writeString(dir.resolve("small"),HEADER+block("a_KO",49));
        Path dest=call(0,"score","--cells",p.toString());
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(Files.readString(dest.resolve("cluster-stats.tsv")).contains("TOO_FEW_CELLS"));
        assertTrue(Files.readString(dest.resolve("scores.tsv")).contains("\tNA"));
        assertFalse(Files.exists(dest.resolve("grid.tsv")));
    }

    @Test void inconsistentCellOrder() throws Exception {
        Path p=Files.writeString(dir.resolve("changed"),HEADER+block("a_KO",51)+block("a_OE",51).replace("\tc1\t","\tz1\t"));
        call(2,"score","--cells",p.toString(),"--details","true");
    }

    @Test void repeatedBlocksAndDuplicateIds() throws Exception {
        String a=block("a_KO",2);
        Path p=Files.writeString(dir.resolve("repeated"),HEADER+a+block("a_OE",2)+a);
        call(2,"score","--cells",p.toString());
        Files.writeString(p,HEADER+a+a);
        call(2,"score","--cells",p.toString());
    }

    @Test void nonfiniteOrMalformed() throws Exception {
        Path p=Files.writeString(dir.resolve("bad"),HEADER+block("a_KO",2).replace("\t-1\t","\tNaN\t"));
        call(2,"score","--cells",p.toString());
        call(2,"summarize","--scores",p.toString());
        call(2,"score");
    }

    @Test void unavailable() throws Exception {
        call(3,"score","--cells",dir.resolve("missing").toString());
        call(3,"summarize","--scores",dir.resolve("missing").toString());
    }

    @Test void cutsAndFeatures() {
        assertArrayEquals(new double[]{1,2,3,4,5,6,7,8,9},CellOracleScore.cuts(0,10));
        assertArrayEquals(new double[]{2,3,4,6,9,8,12,18,27},CellOracleScore.features(2,3));
        assertThrows(IllegalArgumentException.class,()->CellOracleScore.cuts(0,0));
    }

    @Test void rejectExisting() throws Exception {
        Path keep=Files.writeString(dir.resolve("scores.tsv"),"preserve");
        assertEquals(2,CellOracleCli.run(new String[]{"score","--out",dir.toString()},System.out,System.err));
        assertEquals("preserve",Files.readString(keep));
    }
}
