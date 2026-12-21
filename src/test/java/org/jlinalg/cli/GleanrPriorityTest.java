/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GleanrPriorityTest {
    @TempDir Path tmp;
    private String log;
    private static final String QC="chrom\tpos\tref\talt\trsid\thigh_quality\taf_EUR\tinfo\n";
    private static final String A="1\t10\tA\tT\trs1\ttrue\t0.2\t0.95\n";
    private static final String B="1\t20\tG\tT\trs2\ttrue\t0.3\t0.99\n";
    private static final String H="SNP\tP\tFRQ\n";
    private static final String ROSTER="trait\tfile\nx\tx.tsv\ny\ty.tsv\nz\tz.tsv\n";

    private void write(String file,String text) throws Exception {
        Files.writeString(tmp.resolve(file),text);
    }

    private void setup() throws Exception {
        write("roster",ROSTER);
        write("x.tsv",H+"rs1\t1e-30\t0.5\nrs2\t1e-6\t0.01\n");
        write("y.tsv",H+"rs1\t1e-5\t0.5\nrs2\t1e-6\t0.999\n");
        write("z.tsv","variant\tP\nrs1\t0.01\n");
        write("qc",QC+A+B);
        write("hm","ID\nrs1\nrs2\n");
        write("ref","1:10:A:T\n1:20:T:G\n");
        write("bed.fam","f a 0 0 1 -9\nf b 0 0 1 -9\nf c 0 0 1 -9\nf d 0 0 1 -9\n");
        write("bed.bim","1 1:10 0 10 A T\n1 1:20 0 20 G T\n");
        Files.write(tmp.resolve("bed.bed"),new byte[]{0x6c,0x1b,1,(byte)0xf0,(byte)0xf0});
    }

    private int invoke(String name,String... more) {
        var opts=new ArrayList<String>();
        for (var p:Map.of("gleanr-studies","roster","bfile","bed","variant-qc","qc",
                "hapmap3","hm","reference-ids","ref","out",name).entrySet()) {
            opts.add("--"+p.getKey());
            opts.add(tmp.resolve(p.getValue()).toString());
        }
        Collections.addAll(opts,more);
        var bytes=new ByteArrayOutputStream();
        var stream=new PrintStream(bytes);
        int code=PlinkClumpCli.run(opts.toArray(String[]::new),stream,stream);
        log=bytes.toString();
        return code;
    }

    private List<Map<String,String>> read(String file) throws IOException {
        try (var table=PhmTables.open(tmp.resolve(file))) {
            return table.getRecords().stream().map(r->r.toMap()).toList();
        }
    }

    @Test void readsConcatenatedGzipAndWarnsBeforeFrqFiltering() throws Exception {
        setup();
        String file="x.tsv.bgz";
        try (var raw=Files.newOutputStream(tmp.resolve(file))) {
            for (String part:List.of("SNP\tP\tFRQ\tN\nrs28463616_A\t1e-8\t0.001\t40\n",
                    "rs2\t1e-6\t0.01\t40\n")) {
                var block=new java.util.zip.GZIPOutputStream(raw);
                block.write(part.getBytes(java.nio.charset.StandardCharsets.UTF_8));
                block.finish();
            }
        }
        write("roster",ROSTER.replace("x.tsv",file));
        assertEquals(0,invoke("compressed"),log);
        assertTrue(log.contains("rs28463616_A"));
        assertEquals("1",read("compressed/studies.tsv").get(0).get("low_frq"));
        assertEquals("2",read("compressed/leads.tsv").get(0).get("hit_studies"));
    }

    @Test void countsOverAllStudiesDriveSelectionInsteadOfMinimumP() throws Exception {
        setup();
        assertEquals(0,invoke("result"),log);
        assertTrue(log.contains("RANKING SCORE"));
        assertTrue(log.contains("No FRQ"));
        var rows=read("result/candidates.tsv");
        assertEquals("true",rows.get(0).get("palindromic"));
        assertEquals("ALT_REF",rows.get(1).get("reference_order"));
        assertEquals(List.of("0.75","0.5"),rows.stream().map(r->r.get("priority")).toList());
        var leads=read("result/leads.tsv");
        assertEquals(1,leads.size());
        assertEquals("rs2",leads.get(0).get("rsid"));
        assertEquals("2",leads.get(0).get("hit_studies"));
    }

    @Test void duplicateIdsBeforeInfoAndPositionOnlyBackMapping() throws Exception {
        setup();
        write("qc",QC+A+B+"1\t30\tA\tC\trs1\ttrue\t0.2\t0.1\n1\t20\tC\tG\trs3\ttrue\t0.2\t0.98\n");
        assertEquals(0,invoke("fit"),log);
        assertEquals("REPEATED_RSID",read("fit/candidates.tsv").get(0).get("decision"));
        assertEquals(1,read("fit/leads.tsv").size());
        assertEquals("false",read("fit/mapped-rsids.tsv").get(1).get("nominated_lead"));
        assertTrue(log.contains("AMBIGUOUS BACK-MAPPING"));
    }

    @Test void noSurvivorsAndDuplicatePositions() throws Exception {
        setup();
        write("qc",QC+A+B.replace("\t20\t","\t10\t"));
        write("ref","1:10:A:T\n1:10:T:G\n");
        assertEquals(0,invoke("none"),log);
        assertTrue(log.contains("NO RESULT"));
        assertTrue(read("none/candidates.tsv").stream().allMatch(r->"REPEATED_POSITION".equals(r.get("decision"))));
        assertFalse(Files.exists(tmp.resolve("none/clumped.tsv")));
        write("qc",QC+A.replace("0.2\t","0.01\t")+B.replace("0.99","0.9"));
        assertEquals(0,invoke("cutoffs"),log);
        assertTrue(read("cutoffs/priority.tsv").isEmpty());
    }

    @Test void hlaIsAnOpenIntervalOnChrSix() {
        for (int pos:new int[]{28477796,28477797,33448353,33448354}) {
            assertEquals(pos==28477797 || pos==33448353,
                    new GleanrVariants.Variant("rs1","6",pos,"T","G",1).hla());
            assertFalse(new GleanrVariants.Variant("rs2","5",pos,"T","G",1).hla());
        }
    }

    @Test void rejectRepeatedStudiesAndRepeatedHits() throws Exception {
        setup();
        write("roster",ROSTER.replace("z.tsv","x.tsv"));
        assertEquals(2,invoke("repeatedFile"));
        write("roster",ROSTER.replace("z\t","x\t"));
        assertEquals(2,invoke("repeatedName"));
        write("roster",ROSTER);
        write("x.tsv",H+"rs1\t0\t.2\nrs1\t0\t.3\n");
        assertEquals(2,invoke("repeatedHit"));
        assertTrue(log.contains("Repeated qualifying variant"));
        assertFalse(Files.exists(tmp.resolve("repeatedHit/priority.tsv")));
    }

    @Test void noPartialResultsForBadOrMissingInputs() throws Exception {
        setup();
        assertEquals(2,invoke("wrong","--p1","0.05"));
        write("bed.bim","1 1:10 0 10 A T\n1 1:20 0 22 G T\n");
        assertEquals(2,invoke("mismatch"));
        assertTrue(log.contains("BIM coordinates"));
        assertFalse(Files.exists(tmp.resolve("mismatch/candidates.tsv")));
        for (String p:List.of("NaN","-1","1.01")) {
            write("x.tsv",H+"rs1\t"+p+"\t.2\n");
            assertEquals(2,invoke("invalid"+p));
        }
        write("roster",ROSTER.replace("x.tsv","absent.tsv"));
        assertEquals(3,invoke("absent"));
        assertTrue(log.contains("SKIP3"));
        assertTrue(Files.readString(tmp.resolve("absent/WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(tmp.resolve("absent/studies.tsv")));
    }
}
