/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SevenBridgesNrdTest {
    @TempDir Path tmp;
    static final String METRICS="sample\tfreemix\tdouble_error_fraction\tcoverage_15x\tproper_pairs\tmin_length\tnrd\n";
    static final String GOOD="\t.01\t1/501\t.95\t.96\t101\t-\n";
    static final String HEADER="chromosome\treport\n";

    static String sample(String name,long ra,long x,String pct) {
        String[] cells=new String[25];
        Arrays.fill(cells,"0");
        cells[0]="10";
        cells[2]=""+x;
        cells[6]=""+ra;
        cells[8]="7";
        cells[21]="4";
        return "GCsS\t2\t"+name+"\t"+pct+"\t10\t"+ra+"\t0\t"+x+"\t0\t0\t0.800000\n"
                +"GCiS\t2\t"+name+"\t100.000\t0\t0\t0\t0\t0\t1\t0\n"
                +"GCTs\t"+name+"\t"+String.join("\t",cells)+"\n"
                +"GCTi\t"+name+"\t0".repeat(11)+"\t1"+"\t0".repeat(13)+"\n";
    }

    private int serial;
    private Path run(String rows,String metrics,int expected) throws IOException {
        var dir=tmp.resolve("out"+(++serial));
        var args=new ArrayList<>(List.of("seven-bridges-qc","nrd","--out",dir.toString(),"--no-log","--no-config"));
        if (rows!=null) {
            var file=Files.writeString(tmp.resolve("list.tsv"),HEADER+rows);
            args.addAll(List.of("--input",file.toString()));
        }
        if (metrics!=null) {
            var file=Files.writeString(tmp.resolve("metrics.tsv"),METRICS+metrics);
            args.addAll(List.of("--metrics",file.toString()));
        }
        var log=new ByteArrayOutputStream();
        var stream=new PrintStream(log);
        assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected!=0) {
            String code=expected==3?"SKIP3":"FAIL2";
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(code));
            assertTrue(log.toString().contains(code));
            try (var files=Files.list(dir)) { assertTrue(files.noneMatch(p->p.toString().endsWith(".tsv"))); }
        }
        return dir;
    }

    @Test void samePrintedPercentCanMeanPassOrFail() throws IOException {
        Files.writeString(tmp.resolve("stats"),sample("a",4901,100,"2.000")+sample("b",49,1,"2.000")
                +sample("c",0,0,"0.000")+sample("d",63,1,"1.562")+sample("e",1,0,"0.000"));
        Path dir=run("X\tstats\n","a"+GOOD+"b"+GOOD+"c"+GOOD+"d"+GOOD+"e"+GOOD+"f"+GOOD.replace(".95",".91"),0);
        var rows=Files.readAllLines(dir.resolve("decisions.tsv"));
        assertTrue(rows.get(1).endsWith("PROCEED\tPASS"));
        assertTrue(rows.get(2).endsWith("PROCEED\tFAIL"));
        assertTrue(rows.get(3).endsWith("PROCEED\tMISSING"));
        assertTrue(rows.get(4).endsWith("PROCEED\tPASS"));
        assertTrue(rows.get(5).endsWith("PROCEED\tPASS"));
        assertTrue(rows.get(6).contains("\tTOP_UP\t"));
        assertTrue(Files.readString(dir.resolve("samples.tsv")).contains("c\t1\tSNP\t10\t0\t0\t0\t0\t0\t0\t0\t-\t-\t-"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("MISSING SNP NRD"));
    }

    @Test void weightsInformativeSitesAndPreservesAllGenotypeCells() throws IOException {
        Files.writeString(tmp.resolve("one"),sample("p",0,1,"100.000"));
        try (var gzip=new GZIPOutputStream(Files.newOutputStream(tmp.resolve("two.gz")))) {
            gzip.write(sample("p",99,0,"0.000").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var dir=run("1\tone\n2\ttwo.gz\n","p"+GOOD,0);
        assertEquals(List.of("p\t2\tSNP\t20\t99\t0\t1\t0\t0\t1\t100\t0.01\t-\t-",
                "p\t2\tINDEL\t0\t0\t0\t0\t0\t2\t2\t2\t1\t-\t-"),Files.readAllLines(dir.resolve("samples.tsv")).subList(1,3));
        var table=Files.readAllLines(dir.resolve("concordance.tsv"));
        assertEquals(7,table.size());
        assertTrue(table.get(5).startsWith("p\tpooled\t-\tSNP\t20\t0\t1"));
        assertEquals("14",table.get(5).split("\t")[4+8]);
        assertEquals("8",table.get(5).split("\t")[4+21]);
        assertTrue(Files.readString(dir.resolve("decisions.tsv")).contains("PROCEED\tPASS"));
    }

    @Test void standaloneIncludesDisjointSamplesAndOmitsGates() throws IOException {
        Files.writeString(tmp.resolve("a"),sample("one",0,0,"0.000"));
        Files.writeString(tmp.resolve("b"),sample("two",0,0,"0.000"));
        var dir=run("1\ta\n1\tb\n",null,0);
        assertEquals(5,Files.readAllLines(dir.resolve("samples.tsv")).size());
        assertFalse(Files.exists(dir.resolve("decisions.tsv")));
    }

    @Test void noPartialTablesForMalformedRecords() throws IOException {
        String s=sample("one",49,1,"2.000");
        for (String bad:List.of(s+s,s.replace("2.000","2.005"),s.replace("GCTi","unused"),
                s.replace("\t49\t","\t-1\t"),s.replace("GCsS\t2","GCsS\t0"),
                s.replace("GCTs\tone\t10","GCTs\tone\t11"),s.strip()+"\t0\n",s.replace("one","bad id"),"# no records\n")) {
            Files.writeString(tmp.resolve("bad"),bad);
            run("1\tbad\n",null,2);
        }
    }

    @Test void rejectsAmbiguousChromosomesAndIncompleteSamples() throws IOException {
        Files.writeString(tmp.resolve("a"),sample("p",49,1,"2.000"));
        Files.writeString(tmp.resolve("b"),sample("p",50,0,"0.000"));
        Files.writeString(tmp.resolve("c"),sample("q",50,0,"0.000"));
        for (String rows:List.of("","1\ta\n2\ta\n","1\ta\nchr1\tb\n","1\ta\n1\tb\n","1\ta\n2\tc\n"))
            run(rows,null,2);
    }

    @Test void metricsMustMatchEligibleSetAndLeaveNrdBlank() throws IOException {
        Files.writeString(tmp.resolve("a"),sample("p",49,1,"2.000"));
        for (String m:List.of("p"+GOOD.replace("-","0"),"p"+GOOD.replace(".96",".95"),"p"+GOOD+"q"+GOOD,"q"+GOOD))
            run("1\ta\n",m,2);
    }

    @Test void missingPrerequisitesSkip() throws IOException {
        run(null,null,3);
        run("1\tmissing.txt\n",null,3);
    }

    @Test void checksCountOverflowAndExactThresholdAtLongPrecision() throws IOException {
        Files.writeString(tmp.resolve("a"),sample("p",Long.MAX_VALUE,0,"0.000"));
        Files.writeString(tmp.resolve("b"),sample("p",1,0,"0.000"));
        run("1\ta\n2\tb\n",null,2);
        assertEquals("PASS",SevenBridgesQc.identity(180000000000000000L,9000000000000000001L));
        assertEquals("FAIL",SevenBridgesQc.identity(180000000000000000L,9000000000000000000L));
    }
}
