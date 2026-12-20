/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class RemetaMergeTest {
    @TempDir Path temp;
    private static final String HEADER =
            "Name\tChr\tPos\tRef\tAlt\tTrait\tCohort\tModel\tEffect\tLCI_Effect\tUCI_Effect\tPval\tAAF\t"
            + "Num_Cases\tCases_Ref\tCases_Het\tCases_Alt\tNum_Controls\tControls_Ref\tControls_Het\tControls_Alt\tInfo\n";
    private static final String ACATV = "REMETA-ACATV-META";
    private static final String BURDEN = "REMETA-BURDEN-META";
    private static final String SKATO = "REMETA-SKATO-ACAT-META";
    private static final String CSV = "Name,Trait,Model,Pval.remeta,Pval.standard\n";
    private static final String FAMILIES = "A.GENE,BMI,ACATV-ACAT,0.01,0.03\n"
            + "A.GENE,BMI,BURDEN-ACAT,0.07,0.2\nA.GENE,BMI,SKATO-ACAT,0.31,0.4\n";
    private static final String REPORTED = "A.GENE,BMI,GENE_P,0.08,0.2\n";

    private static String row(String mask, String model, String p, String info) {
        String alt = mask == null ? "set" : mask + ".0.01";
        String name = mask == null ? "A.GENE" : "A.GENE." + alt;
        return name + "\t1\t100\tref\t" + alt + "\tBMI\tUKB\t" + model + "\tNA\tNA\tNA\t" + p
                + "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t" + info + "\n";
    }

    private static String row(String mask, String model, double p) {
        return row(mask,model,Double.toString(p),"SOURCE=example");
    }

    private Path write(String content) throws IOException {
        return Files.writeString(Files.createTempFile(temp,"input-", ".txt"),content);
    }

    private Path gzip(String content) throws IOException {
        Path file = Files.createTempFile(temp,"input-", ".tsv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(content.getBytes(UTF_8));
        }
        return file;
    }

    private List<Map<String,String>> run(int expected, String... options) throws IOException {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("merge"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out",out.toString()));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,RemetaMerge.run(args.toArray(String[]::new),console,console),log::toString);
        }
        Path results = out.resolve("results.tsv");
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker),log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(results));
            return List.of();
        }
        try (var table = PhmTables.open(results,"gene","trait","cohort","model","p","log10p")) {
            return table.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static Map<String,String> find(List<Map<String,String>> rows, String group, String model) {
        var matches = rows.stream().filter(r -> group.equals(r.get("group")) && model.equals(r.get("model"))).toList();
        assertEquals(1,matches.size(),() -> group + " " + model + " in " + rows);
        return matches.get(0);
    }

    // Direct equal-weight Cauchy mean for the moderate probabilities in these fixtures.
    private static double acat(double... p) {
        double sum = 0;
        for (double x : p) sum += 1.0 / Math.tan(Math.PI * x);
        return Math.atan2(1,sum / p.length) / Math.PI;
    }

    private static void check(Map<String,String> r, int n, double p) {
        assertEquals(n,Integer.parseInt(r.get("n_inputs")));
        assertEquals(p,Double.parseDouble(r.get("p")),1e-12);
        assertEquals(-Math.log10(p),Double.parseDouble(r.get("log10p")),1e-12);
    }

    @Test void masksCombineWithinFamilyBeforeEqualWeightAcrossFamilies() throws IOException {
        Path a = write(HEADER + row("m1",ACATV,.02) + row("m1",BURDEN,.15));
        Path b = gzip(HEADER + row("m2",ACATV,.3) + row("m2",SKATO,.4) + row("other",BURDEN,1e-10));
        Path def = write("All m1,m2\nFirst m1\n");
        var rows = run(0,"--htp",a.toString(),b.toString(),"--genep-def",def.toString());
        assertEquals(7,rows.size());
        for (var r : rows) {
            assertEquals("A.GENE",r.get("gene"));
            assertEquals("BMI",r.get("trait"));
            assertEquals("UKB",r.get("cohort"));
        }
        double family = acat(.02,.3);
        check(find(rows,"All","ACATV"),2,family);
        check(find(rows,"All","BURDEN"),1,.15);
        check(find(rows,"All","SKATO"),1,.4);
        check(find(rows,"All","GENE_P"),3,acat(family,.15,.4));
        check(find(rows,"First","ACATV"),1,.02);
        check(find(rows,"First","BURDEN"),1,.15);
        check(find(rows,"First","GENE_P"),2,acat(.02,.15));
    }

    @Test void signedSbatRowsRequireOptInAndAnExactGroupName() throws IOException {
        Path file = write(HEADER + row("m1",ACATV,.03)
                + row(null,"ADD-WGR-BURDEN-SBAT_POS_All",.12)
                + row(null,"ADD-WGR-BURDEN-SBAT_NEG_All-META",.25)
                + row(null,"ADD-WGR-BURDEN-SBAT_POS_Another",1e-7));
        Path def = write("All m1\n");
        var off = run(0,"--htp",file.toString(),"--genep-def",def.toString());
        assertEquals(2,off.size());
        check(find(off,"All","GENE_P"),1,.03);
        var on = run(0,"--htp",file.toString(),"--genep-def",def.toString(),"--include-sbat","true");
        assertEquals(3,on.size());
        check(find(on,"All","SBAT"),2,acat(.12,.25));
        check(find(on,"All","GENE_P"),2,acat(.03,acat(.12,.25)));
    }

    @Test void logTailSurvivesBothLevelsOfCombination() throws IOException {
        Path file = write(HEADER + row("m1",ACATV,"0","SOURCE=test;LOG10P=400")
                + row("m2",ACATV,.08) + row("m1",SKATO,.25));
        var rows = run(0,"--htp",file.toString(),"--genep-def",write("All m1,m2\n").toString());
        assertEquals(400-Math.log10(2),Double.parseDouble(find(rows,"All","ACATV").get("log10p")),1e-10);
        assertEquals(400-Math.log10(4),Double.parseDouble(find(rows,"All","GENE_P").get("log10p")),1e-10);
    }

    @Test void reportedPOverridesOptionalLogOutsideTheUnderflowTail() throws IOException {
        Path file = write(HEADER + row("m1",BURDEN,"0.02","LOG10P=1.7"));
        var rows = run(0,"--htp",file.toString(),"--genep-def",write("All m1\n").toString());
        check(find(rows,"All","GENE_P"),1,.02);
    }

    @Test void zeroWithoutLogAndInvalidProbabilitiesRejectAllResults() throws IOException {
        Path def = write("All m1,m2\n");
        for (String bad : List.of("0","-0.1","1.1","NaN","Infinity")) {
            Path file = write(HEADER + row("m1",ACATV,.01) + row("m2",BURDEN,bad,"SOURCE=example"));
            run(2,"--htp",file.toString(),"--genep-def",def.toString());
        }
    }

    @Test void missingFilesSkipWithoutPartialTables() throws IOException {
        String missing = temp.resolve("unavailable").toString();
        Path file = write(HEADER + row("m1",ACATV,.01));
        run(3,"--htp",file.toString(),missing,"--genep-def",write("All m1\n").toString());
        run(3,"--htp",file.toString(),"--genep-def",missing);
        run(3,"--p127",missing);
    }

    @Test void p127RecomputesCohortsSeparatelyAndKeepsBothReportedValues() throws IOException {
        var rows = run(0,"--p127",write(CSV + REPORTED + FAMILIES).toString());
        assertEquals(2,rows.size());
        assertEquals(Set.of("remeta","standard"),Set.of(rows.get(0).get("cohort"),rows.get(1).get("cohort")));
        for (var r : rows) {
            assertEquals("BMI",r.get("trait"));
            assertEquals("GENE_P",r.get("model"));
            boolean remeta = "remeta".equals(r.get("cohort"));
            check(r,3,remeta ? acat(.01,.07,.31) : acat(.03,.2,.4));
            assertEquals(remeta ? .08 : .2,Double.parseDouble(r.get("reported_p")));
        }
    }

    @Test void p127RequiresOneOfEachFamilyAndOneReportedGeneP() throws IOException {
        String all = CSV + FAMILIES + REPORTED;
        for (String problem : List.of(CSV + FAMILIES, all + REPORTED,
                all + "A.GENE,BMI,ACATV-ACAT,0.01,0.03\n",
                all.replace("A.GENE,BMI,SKATO-ACAT,0.31,0.4\n",""),
                all.replace("0.31,0.4","0.31,NaN"))) {
            run(2,"--p127",write(problem).toString());
        }
    }
}
