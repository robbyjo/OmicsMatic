/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MinimacStudyQcTest {
    @TempDir Path dir;
    private static final String INFO = "SNP\tREF(0)\tALT(1)\tALT_Frq\tMAF\tRsq\tGenotyped\n";
    private static final String VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final String ROSTER = "cohort\trole\tbuild\tvcf\n";
    private Path text(String name,String data) throws IOException { return Files.writeString(dir.resolve(name),data); }
    private int run(String op,String output,String... flags) {
        var args = new ArrayList<>(List.of(op,"--out",dir.resolve(output).toString()));
        args.addAll(List.of(flags));
        try (var quiet = new PrintStream(new ByteArrayOutputStream())) {
            return MinimacToolsCli.run(args.toArray(String[]::new),quiet,quiet);
        }
    }
    private List<String> rows(String name) throws IOException { return Files.readAllLines(dir.resolve(name)); }

    @Test void bbjBoundariesAndMissingChromosome() throws IOException {
        String boundary="chr22:11\tG\tA\t.99\t.01\t.7\tGenotyped";
        Path f=text("input.info",INFO+boundary+"\n22:12\tA\tC\t.1\t.1\t.69999999999999999\tImputed\n"
                +"X:20\tA\tG\t.1\t.1\t1\tImputed\nrs99\tA\tT\t.01\t.01\t.7\tImputed\n"
                +"22:24\tA\tT,C\t.\t.\t.\tImputed\n");
        assertEquals(0,run("result-qc","bbj","--input",f.toString(),"--cohort","bbj1"));
        assertEquals(List.of(INFO.stripTrailing(),boundary),rows("bbj/retained.info.tsv"));
        assertTrue(rows("bbj/summary.tsv").contains("overall\t5\t1\t2\t1\t1\t0"));
        assertEquals(2,run("result-qc","mismatch","--input",f.toString(),"--cohort","bbj1","--chromosome","22"));
        assertFalse(Files.exists(dir.resolve("mismatch/sites.tsv")));
        text("input.info",INFO+"rs99\tA\tT\t.01\t.01\t.7\tImputed\n");
        assertEquals(0,run("result-qc","declared","--input",f.toString(),"--cohort","bbj1","--chromosome","22","--summary-only","true"));
        assertTrue(rows("declared/summary.tsv").contains("overall\t1\t1\t0\t0\t0\t0"));
        assertFalse(Files.exists(dir.resolve("declared/sites.tsv")));
    }

    @Test void strictIpsychAndArrayRulesUseDeclaredPrecision() throws IOException {
        Path f=text("calls.vcf",VCF+"\n1\t10\ta\tA\tT\t.\tPASS\tAF=.01;R2=1\n"
                +"1\t12\tb\tA\tT\t.\tPASS\tAF=.01000000000000001;R2=.8\n"
                +"1\t13\tc\tG\tC\t.\tPASS\tAF=.2;R2=.80000000000000001\n1\t14\td\tG\tA\t.\tPASS\tAF=.15\n");
        assertEquals(0,run("result-qc","ipsych","--cohort","ipsych-age","--input",f.toString()));
        assertTrue(rows("ipsych/summary.tsv").contains("overall\t4\t3\t1\t0\t0\t0"));
        assertEquals(0,run("result-qc","array","--cohort","r022-array","--input",f.toString()));
        assertTrue(rows("array/summary.tsv").contains("overall\t4\t1\t2\t1\t0\t0"));
        assertEquals(3,rows("array/retained.vcf").size());
    }

    @Test void bbjAssociationFrequencyDoesNotImplyRsq() throws IOException {
        Path f=text("assoc.tsv","chromosome\tbase_pair_location\teffect_allele\tother_allele\teffect_allele_frequency\tvariant_id\n"
                +"1\t40\tT\tA\t.99\trs1\n1\t50\tG\tC\t.999\trs2\nX\t30\tG\tA\t#NA\trs3\n"
                +"1\t60\t<INS>\tA\t.25\trs4\n");
        assertEquals(0,run("result-qc","assoc","--cohort","bbj1","--input",f.toString()));
        assertTrue(rows("assoc/summary.tsv").contains("overall\t4\t0\t2\t1\t1\t0"));
        assertTrue(rows("assoc/sites.tsv").get(0).contains("other_allele\teffect_allele"));
        assertTrue(Files.readString(dir.resolve("assoc/WARNINGS.md")).contains("omits per-site Rsq"));
        String[] symbolic = rows("assoc/sites.tsv").get(4).split("\\t", -1);
        assertAll(() -> assertEquals("0.25", symbolic[5]), () -> assertEquals("0.25", symbolic[6]),
                () -> assertEquals("PASS", symbolic[11]), () -> assertEquals("UNSUPPORTED", symbolic[13]));
        assertEquals(1,rows("assoc/retained.associations.tsv").size());
    }

    @Test void intersectionUsesOrderedAllelesAndObservedWgsAlleles() throws IOException {
        text("array.vcf",VCF+"\nchr1\t1\ta\tA\tG\t.\tPASS\tAF=.2;R2=.81\n"
                +"chr1\t2\tb\tC\tT\t.\tPASS\tAF=.2;R2=.99\nchr1\t3\tc\tA\tG\t.\tPASS\tAF=.2;R2=.99\n"
                +"chr1\t4\td\tG\tT\t.\tPASS\tAF=.2;R2=.99\nchr1\t5\te\tA\tC\t.\tPASS\tAF=.2;R2=.99\n"
                +"chr1\t6\tf\tA\tG\t.\tPASS\tAF=.2;R2=.99\n");
        text("wgs.vcf",VCF+"\tFORMAT\tx\ty\n1\t1\tr1\tA\tG\t.\tPASS\t.\tGT\t0|.\t1/0\n"
                +"1\t2\tr2\tC\tT\t.\tPASS\tAC=1;AN=100\tGT\t0|1\t0|0\n1\t3\tr3\tA\tG\t.\t.\tAC=3;AN=100\tGT\t0|0\t0|0\n"
                +"1\t4\tr4\tT\tG\t.\tPASS\tAF=.1\tGT\t0|0\t0|0\n1\t5\tr5\tA\tC\t.\tPASS\t.\tGT\t./.\t.|.\n"
                +"1\t6\tr6\tA\tG\t.\tLowQual\tAF=.2\tGT\t0|0\t0|0\n");
        Path roster=text("roster.tsv",ROSTER+"first\tarray\tGRCh38\tarray.vcf\nsecond\twgs\tGRCh38\twgs.vcf\n");
        assertEquals(0,run("intersect-cohorts","joint","--cohorts",roster.toString()));
        assertEquals(List.of("chrom\tpos\tref\talt","1\t1\tA\tG"),rows("joint/retained.tsv"));
        assertTrue(rows("joint/summary.tsv").containsAll(List.of("PASS\t1","FAIL\t2","MISSING_COHORT\t2","UNASSESSED\t2")));
        assertTrue(rows("joint/joint-sites.tsv").contains("1\t4\tG\tT\tMISSING_COHORT\tPASS\tABSENT"));
        assertEquals(0,run("intersect-cohorts","short","--cohorts",roster.toString(),"--summary-only","true"));
        assertEquals(rows("joint/summary.tsv"),rows("short/summary.tsv"));
        assertFalse(Files.exists(dir.resolve("short/joint-sites.tsv")));
    }

    @Test void duplicateKeysAndMixedBuildsFailWithoutScientificOutput() throws IOException {
        String row="1\t1\tv\tA\tG\t.\tPASS\tAF=.1;R2=.9\n";
        text("a.vcf",VCF+"\n"+row+row);
        text("b.vcf",VCF+"\n"+row);
        Path roster=text("roster.tsv",ROSTER+"a\tarray\tGRCh38\ta.vcf\nb\twgs\tGRCh38\tb.vcf\n");
        assertEquals(2,run("intersect-cohorts","dup","--cohorts",roster.toString()));
        assertTrue(Files.readString(dir.resolve("dup/WARNINGS.md")).contains("Duplicate allele key"));
        assertFalse(Files.exists(dir.resolve("dup/retained.tsv")));
        text("roster.tsv",ROSTER+"a\tarray\tGRCh37\ta.vcf\nb\twgs\tGRCh38\tb.vcf\n");
        assertEquals(2,run("intersect-cohorts","build","--cohorts",roster.toString()));
        assertTrue(Files.readString(dir.resolve("build/WARNINGS.md")).contains("Mixed genome builds"));
    }

    @Test void ambiguousWgsCountsCannotChangeAnEligibilityDecision() throws IOException {
        text("array.vcf",VCF+"\n1\t24\tx\tA\tC\t.\tPASS\tAF=.2;R2=.99\n");
        Path roster=text("pair.tsv",ROSTER+"aa\tarray\tGRCh38\tarray.vcf\nss\twgs\tGRCh38\twgs.vcf\n");
        int i=0;
        for (String info : List.of("AC=1;AC=2;AN=100", "AC=2;AN=200;AN=100",
                "AF=.25;AC=.;AC=1", "AC;AN=100", "AC=2;AN=", "AC=-1;AN=2", "AC=3;AN=2")) {
            text("wgs.vcf",VCF+"\n1\t24\tx\tA\tC\t.\tPASS\t"+info+"\n");
            String output="bad-counts-"+i++;
            assertEquals(2,run("intersect-cohorts",output,"--cohorts",roster.toString()),info);
            assertFalse(Files.exists(dir.resolve(output+"/retained.tsv")));
            assertTrue(Files.readString(dir.resolve(output+"/WARNINGS.md")).contains("1:24"));
        }
        text("wgs.vcf",VCF+"\tFORMAT\ts\n1\t24\tx\tA\tC\t.\tPASS\tAC=.;AN=.\tGT\t0/1\n");
        assertEquals(0,run("intersect-cohorts","fallback","--cohorts",roster.toString()));
        assertEquals(List.of("chrom\tpos\tref\talt","1\t24\tA\tC"),rows("fallback/retained.tsv"));
    }

    @Test void malformedContigsCannotBecomeJoinKeys() throws IOException {
        Path roster=text("pair.tsv",ROSTER+"aa\tarray\tGRCh38\tarray.vcf\nss\twgs\tGRCh38\twgs.vcf\n");
        int i=0;
        for (String chrom : List.of("chr", "Chr ", ".", "chr.", "1 2")) {
            String vcf=VCF+"\n"+chrom+"\t7\ty\tG\tA\t.\tPASS\tAF=.2;R2=.9\n";
            Path input=text("array.vcf",vcf);
            text("wgs.vcf",vcf);
            String name="invalid-"+i++;
            assertEquals(2,run("result-qc",name,"--input",input.toString(),"--cohort","r022-array"));
            assertEquals(2,run("intersect-cohorts",name+"-join","--cohorts",roster.toString()));
            assertFalse(Files.exists(dir.resolve(name+"-join/retained.tsv")));
        }
    }

    @Test void fileAliasesAreNotSeparateCohorts() throws IOException {
        Path input=text("array.vcf",VCF+"\n1\t8\tz\tA\tC\t.\tPASS\tAF=.2;R2=.9\n");
        try {
            Files.createLink(dir.resolve("alias.vcf"), input);
        } catch (UnsupportedOperationException | java.nio.file.FileSystemException e) {
            org.junit.jupiter.api.Assumptions.abort("Hard links unavailable on this filesystem");
        }
        Path roster=text("pair.tsv",ROSTER+"aa\tarray\tGRCh38\tarray.vcf\nss\twgs\tGRCh38\talias.vcf\n");
        assertEquals(2,run("intersect-cohorts","alias","--cohorts",roster.toString()));
        assertFalse(Files.exists(dir.resolve("alias/retained.tsv")));
        assertTrue(Files.readString(dir.resolve("alias/WARNINGS.md")).contains("same VCF"));
    }
}
