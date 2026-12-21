/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SequenzaTimingTest {
    @TempDir Path root;
    static final String SEG="tumor_id\t#CHROM\tstart_pos\tend_pos\tmajCN\tminCN\n";
    static final String MUT="tumor_id\t#CHROM\tPOS\tmutCN\n";
    static final String VAF="tumor_id\t#CHROM\tPOS\tvaf\tnormalCN\n";
    static final String CALLS="chromosome\tstart.pos\tend.pos\tused\tCNt\tA\tB\tLPP\tstatus\n";
    static final String SIG="tumor_id\tv3_1\n";
    static final String ONE="a\tchr1\t10\t50\t2\t1\n";

    String file(String text) throws IOException {
        return Files.writeString(Files.createTempFile(root,"test",".tsv"),text).toString();
    }

    Path run(int code,String mode,String... opts) throws IOException {
        var path=root.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of(mode,"--out",path.toString()));
        args.addAll(List.of(opts));
        var buf=new ByteArrayOutputStream();
        try (var log=new PrintStream(buf)) {
            assertEquals(code,SequenzaCli.run(args.toArray(String[]::new),log,log),buf::toString);
        }
        assertTrue(Files.readString(path.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        for (String f:List.of("assignments","segments","gaps","trajectory","cumulative"))
            assertEquals(code==0 && (mode.equals("timing") || !Set.of("assignments","segments").contains(f)),
                    Files.exists(path.resolve(f+".tsv")),f);
        return path;
    }

    List<String> body(Path dir,String name) throws IOException {
        return Files.readAllLines(dir.resolve(name+".tsv")).stream().skip(1).toList();
    }

    @Test void preservesThresholdDifferencesAndAllRows() throws Exception {
        var t=run(0,"timing","--segments",file(SEG+ONE+"a\tchr1\t50\t80\t2\t2\nb\tchr1\t10\t50\t1\t0\n"),
                "--mutations",file(MUT+"a\tchr1\t10\t2\na\tchr1\t50\t1\na\tchr1\t60\t3\n"
                        +"a\tchr1\t12\t1.5\na\tchr1\t12\t1.5001\na\tchr1\t15\t0.75\na\tchr1\t16\t1\n"
                        +"b\tchr1\t12\t1\nc\tchr1\t12\t1\n"),
                "--signatures",file("tumor_id\tv3_1\tv3_5\na\t20\t30\nb\t10\t0\n"));
        var a=body(t,"assignments");
        assertEquals(9,a.size());
        assertEquals(3,a.stream().filter(s->s.endsWith("\tOUTSIDE")).count());
        assertTrue(a.get(2).endsWith("\tBALANCED"));
        assertTrue(a.get(3).endsWith("\tPOST\tUNCLASSIFIED\tASSIGNED"));
        assertTrue(a.get(4).endsWith("\tPRE\tPRE\tASSIGNED"));
        assertTrue(a.get(5).endsWith("\tPOST\tUNCLASSIFIED\tASSIGNED"));
        assertTrue(a.get(6).endsWith("\tPOST\tPOST\tASSIGNED"));
        assertTrue(body(t,"segments").contains("a\tchr1:10-50\tTIMED\t4\t1\t3\t1\t2\t20.0\t30.0\t50.0"));
        assertTrue(body(t,"trajectory").get(0).contains("\t4\t1\t3\t0.2\t0.6\t0.25\t"));
        assertTrue(body(t,"gaps").get(1).startsWith("b\t1\t0\tNA\tNA\tNA\t"));
        assertTrue(body(t,"cumulative").isEmpty());
    }

    @Test void callStatusAndAllelicPurity() throws Exception {
        var d=run(0,"timing","--calls",file(CALLS+"1\t10\t50\t0\t3\t2\t1\t0\tCALLED\n"
                        +"1\t51\t70\t1\t3\tNA\tNA\t0\tRATIO_ONLY\n"),
                "--purity",file("cellularity\tploidy\n0.5\t2\n"),
                "--mutations",file(VAF+"a\tchr1\t16\t0.3\t2\na\tchr1\t17\t0.31\t2\na\tchr1\t52\t0.4\t2\n"),
                "--signatures",file(SIG+"a\t20\n"));
        var a=body(d,"assignments");
        assertTrue(a.get(0).endsWith("\t1.5\t1.5\tPOST\tUNCLASSIFIED\tASSIGNED"));
        assertTrue(a.get(1).endsWith("\tPRE\tPRE\tASSIGNED"));
        assertTrue(a.get(2).endsWith("\tNO_ALLELIC_CALL"));
        assertEquals(1,body(d,"trajectory").size());
    }

    @Test void centromereContainmentMissingAndZeroWeight() throws Exception {
        var d=run(0,"timing","--segments",file(SEG+"a\tchr1\t99\t3000200\t2\t0\n"
                +"b\tchr1\t100\t3000200\t2\t0\nc\tchr1\t99\t3000201\t2\t0\n"+ONE.replace("chr1","chrX")),
                "--centromeres",file("chromosome\texclude_start\texclude_end\nchr1\t1000100\t2000200\n"),
                "--mutations",file(MUT+"a\tchr1\t120\t2\nb\tchr1\t120\t2\nc\tchr1\t120\t1\n"),
                "--signatures",file(SIG+"c\t0\n"));
        assertTrue(body(d,"assignments").get(1).endsWith("\tCENTROMERE"));
        assertTrue(body(d,"segments").stream().anyMatch(r->r.contains("\tNO_MUTATIONS\t")));
        var rows=body(d,"trajectory");
        assertEquals(2,rows.size());
        assertTrue(rows.get(0).contains("\tNA\tNA\tNA\t"));
        assertTrue(rows.get(1).contains("\t0.0\t0.0\tNA\t"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("2 undefined ratios"));
    }

    @Test void eligibilityRoundTripAndTampering() throws Exception {
        var d=run(0,"timing","--segments",file(SEG+ONE+"a\tchr1\t51\t80\t2\t1\na\tchr1\t81\t100\t2\t1\n"),
                "--mutations",file(MUT+"a\tchr1\t12\t2\n".repeat(2)+"a\tchr1\t18\t1\n".repeat(8)
                        +"a\tchr1\t60\t2\n".repeat(9)+"a\tchr1\t68\t1\n".repeat(3)+"a\tchr1\t95\t1\n".repeat(11)),
                "--signatures",file(SIG+"a\t100\n"),"--hrd",file("tumor_id\tprop\na\t0.2\n"));
        assertEquals(List.of("a\t3\t2\t0.2\t0.75\t0.55\t0.2\t0"),body(d,"gaps"));
        assertEquals(3,body(d,"cumulative").size());
        assertTrue(body(d,"cumulative").get(2).endsWith("\t1\t0.75\t1"));
        var table=d.resolve("trajectory.tsv");
        var replay=run(0,"trajectory","--input",table.toString(),"--hrd",file("tumor_id\tprop\na\t0.21\n"));
        assertTrue(body(replay,"gaps").get(0).endsWith("\t1"));
        assertEquals(body(d,"cumulative"),body(replay,"cumulative"));
        for (String bad:List.of("\t0.3\tchr1:10-50","\t0.2\tchr1:10-51"))
            run(2,"trajectory","--input",file(Files.readString(table).replace("\t0.2\tchr1:10-50",bad)));
    }

    @Test void invalidOrUnavailableInputsLeaveNoTables() throws Exception {
        String w=file(SIG+"a\t20\n"),m=file(MUT+"a\tchr1\t11\t2\n"),s=file(SEG+ONE);
        run(3,"timing","--segments",s,"--mutations",m,"--signatures",root.resolve("absent").toString());
        run(2,"timing","--segments",s,"--calls",s,"--mutations",m,"--signatures",w);
        run(2,"timing","--segments",file(SEG+ONE+"a\tchr1\t49\t60\t3\t0\n"),"--mutations",m,"--signatures",w);
        run(2,"timing","--segments",s,"--mutations",file(MUT+"a\tchr1\t12\tNaN\n"),"--signatures",w);
        run(2,"timing","--segments",s,"--mutations",file(VAF+"a\tchr1\t12\t1.2\t2\n"),
                "--signatures",w,"--purity",file("tumor_id\tcellularity\na\t0.7\n"));
        run(2,"timing","--calls",file(CALLS+"1\t10\t30\ttrue\t2\t2\t1\t0\tCALLED\n"),"--mutations",m,"--signatures",w);
        run(2,"timing","--calls",file(CALLS+"1\t10\t30\ttrue\t3\t2\t1\t0\tCALLED\n"),"--mutations",m,"--signatures",file(SIG+"b\t20\n"));
    }
}
