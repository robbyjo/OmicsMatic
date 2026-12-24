/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.jlinalg.cli.PopulationFrequency.Fraction;
import static org.junit.jupiter.api.Assertions.*;

class PopulationScreenTest {
    @TempDir Path tmp;
    private static final String SPECS = "population\tsource\trelease\tgenome_build\tvcf\tindex\tac\tan\taf\n";
    private static final String STUDY = "variant_id\tstudy_af\tcall_rate\tdiff_p\thwe_control_p\thwe_case_p\n";
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##INFO=<ID=EUR_AF,Number=A,Type=Float,Description=\"EUR\">\n"
            + "##INFO=<ID=AF_nfe,Number=A,Type=Float,Description=\"NFE\">\n"
            + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Global\">\n"
            + "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"ALT count\">\n"
            + "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Number\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private static final String PANELS = "NFE\tgnomAD\t2\tGRCh37\tp.vcf\t.\t.\t.\tAF_nfe\n"
            + "EUR\t1000G\t3\tGRCh37\tp.vcf\t.\t.\t.\tEUR_AF\n"
            + "TOPMED\tTOPMed\tr2\tGRCh37\tp.vcf\t.\t.\t.\tAF\n";

    private Path run(int expected, String name, String data, String panels, String vcf, String... options)
            throws Exception {
        Path out = tmp.resolve(name);
        Files.writeString(tmp.resolve("p.vcf"),HEADER+vcf);
        Path input = Files.writeString(tmp.resolve("input.tsv"),data);
        Path config = Files.writeString(tmp.resolve("panels.tsv"),SPECS+panels);
        var args = new ArrayList<>(List.of("population-frequency","--input",input.toString(),
                "--panels",config.toString(),"--build","GRCh37","--out",out.toString()));
        args.addAll(List.of(options));
        var buf = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buf)) {
            assertEquals(expected,StudyStatsCli.run(args.toArray(String[]::new),stream,stream),buf::toString);
        }
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("screening.tsv")));
            assertFalse(Files.exists(out.resolve("frequencies.tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
        }
        return out;
    }

    @ParameterizedTest @CsvSource({"lt,EXCLUDE","le,PASS"})
    void maskComparesAltAndRespectsEquality(String relation, String boundary) throws Exception {
        var out = run(0,"mask","variant_id\n1:1:A:C\n1:2:G:A\n1:3:A:C\n1:4:G:C\n",
                "GRP\tgnomAD\t4.1\tGRCh37\tp.vcf\t.\tAC\tAN\t.\n",
                "1\t1\t.\tA\tC\t.\tPASS\tAC=1;AN=100\n"
                + "1\t2\t.\tG\tA\t.\tPASS\tAC=999;AN=1000\n"
                + "1\t4\t.\tG\tC\t.\tPASS\tAC=0;AN=0\n",
                "--profile","annotate","--max-af",".01","--relation",relation);
        var results = Files.readAllLines(out.resolve("screening.tsv"));
        assertEquals(boundary,results.get(1).split("\t")[1]);
        assertEquals("EXCLUDE",results.get(2).split("\t")[1]);
        assertTrue(results.get(3).contains("\tUNRESOLVED\t.\tGRP_NOT_FOUND"));
        assertTrue(results.get(4).contains("\tUNRESOLVED\t.\tGRP_ZERO_AN"));
    }

    @ParameterizedTest @CsvSource({"2,41,.025","2,9,.125"})
    void ratioBoundariesAreExact(int n, int k, String limit) {
        Fraction zero = Fraction.of(BigDecimal.ZERO);
        Fraction ref = new Fraction(BigDecimal.valueOf(n),BigDecimal.valueOf(k));
        Fraction d = PopulationScreen.discrepancy(zero,ref);
        assertEquals(0,d.compare(new BigDecimal(limit)));
        assertNull(PopulationScreen.discrepancy(zero,zero));
    }

    @Test void r048UsesStudyMafAndSeparateCaseControlThresholds() throws Exception {
        String qual = "\t1e-4\t1e-5\t1e-12\n";
        String data = STUDY+"1:1:A:C\t.99\t.95"+qual+"1:2:A:T\t.2\t1"+qual+"1:3:G:C\t.009\t.9799"+qual
                + "1:4:A:C\t.5\t1\t0\t1e-6\t1e-13\n1:5:C:A\t0\t1"+qual
                + "1:6:A:C\t.3\t1"+qual+"1:7:A:C\t.3\t1"+qual;
        String panel = "1\t1\t.\tA\tC\t.\tPASS\tAF_nfe=.99;AF=.01\n"
                + "1\t2\t.\tA\tT\t.\tPASS\tAF_nfe=.2;AF=.2;EUR_AF=.55\n"
                + "1\t3\t.\tG\tC\t.\tPASS\tAF_nfe=.01;AF=.01;EUR_AF=.449999\n"
                + "1\t4\t.\tA\tC\t.\tPASS\tAF_nfe=.01;AF=.01\n"
                + "1\t5\t.\tC\tA\t.\tPASS\tAF_nfe=0;AF=0\n"
                + "1\t7\t.\tA\tC,T\t.\tPASS\tAF_nfe=.3,.2;AF=.3,.2\n";
        Path dir = run(0,"qc",data,PANELS,panel,"--profile","r048");
        var lines = Files.readAllLines(dir.resolve("screening.tsv"));
        assertEquals(8,lines.size());
        assertTrue(lines.get(1).endsWith("PASS\t.\t.\t0.01\t.\t0\t0"));
        assertTrue(lines.get(2).contains("EXCLUDE\tSTRAND_AMBIGUOUS\t.\t0.2\t0.45"));
        assertTrue(lines.get(3).contains("EXCLUDE\tCALL_RATE\t."));
        assertTrue(lines.get(4).contains("DIFF_P,HWE_CONTROL_P,HWE_CASE_P,NFE_DIFFERENCE,TOPMED_DIFFERENCE"));
        assertTrue(lines.get(5).contains("EXCLUDE\tMONOMORPHIC\tNFE_UNDEFINED,TOPMED_UNDEFINED"));
        assertTrue(lines.get(6).contains("UNRESOLVED\t.\tNFE_NOT_FOUND,TOPMED_NOT_FOUND"));
        assertTrue(lines.get(7).contains("UNRESOLVED\t.\tNFE_MULTIALLELIC,TOPMED_MULTIALLELIC"));
    }

    @Test void rejectsConflictsWithoutPartialResults() throws Exception {
        String data = "variant_id\n1:1:A:C\n";
        String row = "1\t1\t.\tA\tC\t.\tPASS\tAF=.2;AF_nfe=.2;EUR_AF=.2\n";
        run(2,"dup",data+"chr1:1:A:C\n",PANELS,row,"--profile","annotate");
        run(2,"relation",data,PANELS,row,"--profile","annotate","--max-af",".01");
        run(2,"fields",data,PANELS,row,"--profile","r048");
        run(2,"override",data,PANELS,row,"--profile","r048","--max-af",".01","--relation","le");
        run(2,"tag",data,PANELS.replace("EUR_AF","AF_xyz"),row,"--profile","annotate");
        run(2,"contig",data,PANELS,row+"chr"+row,"--profile","annotate");
        run(2,"frequency",data,PANELS,row.replace("AF=.2","AF=1.1"),"--profile","annotate");
    }
}
