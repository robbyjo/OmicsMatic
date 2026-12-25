/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import static java.nio.charset.StandardCharsets.UTF_8;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class MagmaAdjustTest {
    private static final String HEADER = "family\ttrait\tkind\tresults\tp_column\tmethod\talpha\tn_tests\n";
    private static final String OUTPUT = "family\ttrait\tkind\tid\tp_column\tp\tmethod\tn_tests\talpha\tadjusted_p\tsignificant";
    @TempDir Path dir;

    private void input(String name, String text) throws IOException {
        Path file = dir.resolve("inputs").resolve(name);
        Files.createDirectories(file.getParent());
        Files.writeString(file, text);
    }

    private Path run(int expected, String... rows) throws IOException {
        input("manifest.tsv", HEADER + String.join("\n", rows) + "\n");
        Path out = dir.resolve("out");
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, UTF_8)) {
            int actual = MagmaToolsCli.run(new String[]{"--method", "adjust", "--families",
                    dir.resolve("inputs/manifest.tsv").toString(), "--out", out.toString()}, log, log);
            assertEquals(expected, actual, bytes.toString(UTF_8));
        }
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected == 0) {
            assertEquals(OUTPUT, Files.readAllLines(out.resolve("results.tsv")).get(0));
            assertTrue(Files.isRegularFile(out.resolve("families.tsv")));
        } else {
            String cause = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(cause));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(cause));
            for (String file : List.of("results.tsv", "families.tsv", "selected.tsv", "work"))
                assertFalse(Files.exists(out.resolve(file)), file);
        }
        return out;
    }

    private static void check(Path out, String family, String trait, String kind, String id, String column,
                              double p, String method, int n, double alpha, Double adjusted, boolean selected)
            throws IOException {
        String key = String.join("\t", family, trait, kind, id, column) + "\t";
        var rows = Files.readAllLines(out.resolve("results.tsv")).stream().filter(s -> s.startsWith(key)).toList();
        assertEquals(1, rows.size(), key);
        String[] fields = rows.get(0).split("\t", -1);
        assertEquals(11, fields.length);
        assertEquals(p, Double.parseDouble(fields[5]), 1e-17);
        assertEquals(method, fields[6]);
        assertEquals(n, Integer.parseInt(fields[7]));
        assertEquals(alpha, Double.parseDouble(fields[8]), 1e-17);
        if (adjusted == null) assertEquals("NA", fields[9]);
        else assertEquals(adjusted.doubleValue(), Double.parseDouble(fields[9]), 1e-14);
        assertEquals(Boolean.toString(selected), fields[10]);
    }

    @Test void bhPoolsOnlyDeclaredFamiliesAndPreservesTiedTestsAcrossTraits() throws IOException {
        String a = "# MAGMA example\nGENE   ZSTAT  P\nG1  2  0.025\nG2 3 1e-2\nG3 -1 0.75\n";
        input("a.out", a);
        input("replicate.tsv", a);
        input("b.out", "GENE P\nG1 .025\nG4 .9\n");
        Path out = run(0,
                "pooled\tA\tgene\ta.out\tP\tbh\t0.05\t5",
                "single\tA\tgene\treplicate.tsv\tP\tbh\t0.05\t3",
                "pooled\tB\tgene\tb.out\tP\tbh\t0.05\t5");
        assertEquals(9, Files.readAllLines(out.resolve("results.tsv")).size());
        assertEquals(3, Files.readAllLines(out.resolve("families.tsv")).size());
        // R p.adjust(c(.025,.01,.75,.025,.9), "BH") applies the reverse cumulative minimum.
        check(out,"pooled","A","gene","G1","P",.025,"bh",5,.05,1.0/24,true);
        check(out,"pooled","A","gene","G2","P",.01,"bh",5,.05,1.0/24,true);
        check(out,"pooled","B","gene","G1","P",.025,"bh",5,.05,1.0/24,true);
        check(out,"pooled","A","gene","G3","P",.75,"bh",5,.05,.9,false);
        check(out,"pooled","B","gene","G4","P",.9,"bh",5,.05,.9,false);
        check(out,"single","A","gene","G1","P",.025,"bh",3,.05,.0375,true);
        check(out,"single","A","gene","G2","P",.01,"bh",3,.05,.03,true);
    }

    @Test void publishedRoundedCutoffAndExactBonferroniCanDisagree() throws IOException {
        String values = "GENE\tP\nA\t2.8299e-6\nB\t2.83e-6\nC\t0.9\n";
        input("genes.tsv", values);
        input("published.tsv", values);
        Path out = run(0,
                "exact\tT\tgene\tgenes.tsv\tP\tbonferroni\t.05\t17674",
                "reported\tT\tgene\tpublished.tsv\tP\tfixed\t2.83e-6\t17674");
        check(out,"exact","T","gene","A","P",2.8299e-6,"bonferroni",17674,.05,.0500156526,false);
        check(out,"exact","T","gene","C","P",.9,"bonferroni",17674,.05,1.0,false);
        check(out,"reported","T","gene","A","P",2.8299e-6,"fixed",17674,2.83e-6,null,true);
        check(out,"reported","T","gene","B","P",2.83e-6,"fixed",17674,2.83e-6,null,false);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void setPropertyAndSelfContainedUseDifferentHeadersAndStrictBoundaries() throws IOException {
        input("sets.out", "# MEAN_SAMPLE_SIZE = 10188\nVARIABLE TYPE NGENES BETA SE P\n"
                + "GO1 SET 20 1 .5 .025\nGO2 SET 40 2 .5 .01\n");
        input("covars.out", "VARIABLE TYPE P\nBrain COVAR .05\n");
        input("self.out", "GENE_SET NGENES MU P\nGO1 20 3 .001\n");
        Path out = run(0,
                "path\tT\tset\tsets.out\tP\tbonferroni\t.05\t2",
                "tissue\tT\tproperty\tcovars.out\tP\tbh\t.05\t1",
                "selftest\tT\tself\tself.out\tP\tbh\t.05\t1");
        check(out,"path","T","set","GO1","P",.025,"bonferroni",2,.05,.05,false);
        check(out,"path","T","set","GO2","P",.01,"bonferroni",2,.05,.02,true);
        check(out,"tissue","T","property","Brain","P",.05,"bh",1,.05,.05,false);
        check(out,"selftest","T","self","GO1","P",.001,"bh",1,.05,.001,true);
    }

    @Test void multiModelRequiresTheRequestedColumn() throws IOException {
        String model = "GENE P_MULTI P_SNPWISE_MEAN P_SNPWISE_TOP1\nG .1 .01 .001\n";
        input("one.out", model);
        input("two.out", model);
        input("three.out", model);
        Path out = run(0,
                "multi\tT\tgene\tone.out\tP_MULTI\tbh\t.05\t1",
                "mean\tT\tgene\ttwo.out\tP_SNPWISE_MEAN\tbh\t.05\t1",
                "top\tT\tgene\tthree.out\tP_SNPWISE_TOP1\tbh\t.05\t1");
        check(out,"multi","T","gene","G","P_MULTI",.1,"bh",1,.05,.1,false);
        check(out,"mean","T","gene","G","P_SNPWISE_MEAN",.01,"bh",1,.05,.01,true);
        check(out,"top","T","gene","G","P_SNPWISE_TOP1",.001,"bh",1,.05,.001,true);
    }

    @Test void roundedZeroIsVisibleAndWarned() throws IOException {
        input("gene.out", "GENE P\nA 0.0\nB 1\n");
        Path out = run(0,"f\tT\tgene\tgene.out\tP\tbh\t.05\t2");
        check(out,"f","T","gene","A","P",0,"bh",2,.05,0.0,true);
        check(out,"f","T","gene","B","P",1,"bh",2,.05,1.0,false);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @ParameterizedTest
    @ValueSource(strings={"NA","NaN","Infinity","-0.1","1.01","unknown","-1e-999","1e-999","1.00000000000000001"})
    void invalidProbabilityRejectsTheEntireAnalysis(String invalid) throws IOException {
        input("valid.out", "GENE P\nA .01\n");
        input("bad.out", "GENE P\nB " + invalid + "\n");
        run(2,"first\tX\tgene\tvalid.out\tP\tbh\t.05\t1",
                "second\tY\tgene\tbad.out\tP\tbh\t.05\t1");
    }

    @ParameterizedTest
    @ValueSource(strings={"GENE P\nA .2\nA .3\n", "GENE P_MULTI\nA .2\nB .3\n",
            "GENE P P\nA .2 .4\nB .3 .2\n", "GENE P\nA .2\nB\n"})
    void rejectDuplicateOrInconsistentRowsAndMissingColumn(String text) throws IOException {
        input("genes.out", text);
        run(2,"f\tT\tgene\tgenes.out\tP\tbh\t.05\t2");
    }

    @ParameterizedTest
    @ValueSource(strings={"set","property","self"})
    void rejectWrongVariableTypeOrSelfContainedHeader(String kind) throws IOException {
        input("wrong.out", "VARIABLE TYPE P\nA " + (kind.equals("set") ? "COVAR" : "SET") + " .01\n");
        run(2,"f\tT\t" + kind + "\twrong.out\tP\tbh\t.05\t1");
    }

    @ParameterizedTest
    @ValueSource(strings={"bh\t.05\t3","bh\t.05\t1","bonferroni\t.05\t1","fixed\t.05\t1"})
    void requireCompleteBhAndNoUndercountForOtherMethods(String tail) throws IOException {
        input("genes.out", "GENE P\nA .01\nB .02\n");
        run(2,"f\tT\tgene\tgenes.out\tP\t" + tail);
    }

    @ParameterizedTest
    @ValueSource(strings={"A\tgene\tb.out\tP\tbh\t.05\t2",
            "B\tgene\tb.out\tP\tbonferroni\t.05\t2", "B\tgene\tb.out\tP\tbh\t.01\t2",
            "B\tgene\tb.out\tP\tbh\t.05\t3", "B\tgene\tb.out\tP_MULTI\tbh\t.05\t2",
            "B\tset\tset.out\tP\tbh\t.05\t2"})
    void rejectDuplicateTraitsAndChangingFamilyDefinitions(String second) throws IOException {
        input("a.out", "GENE P\nG1 .01\n");
        input("b.out", "GENE P P_MULTI\nG2 .02 .03\n");
        input("set.out", "VARIABLE TYPE P\nS SET .01\n");
        run(2,"f\tA\tgene\ta.out\tP\tbh\t.05\t2","f\t" + second);
    }

    @Test void missingResultsSkipWithoutPublishingEarlierTables() throws IOException {
        input("valid.out", "GENE P\nA .01\n");
        run(3,"first\tX\tgene\tvalid.out\tP\tbh\t.05\t1",
                "second\tY\tgene\tabsent.out\tP\tbh\t.05\t1");
    }
    @Test void inclusiveRawThresholdAdmitsEqualityOnlyWhenRequested() throws IOException {
        input("genes.out", "GENE P\nA 2.5e-6\nB .05\n");
        input("manifest.tsv", HEADER + "f\tA\tgene\tgenes.out\tP\tfixed\t2.5e-6\t2\n");
        Path out = dir.resolve("le");
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, UTF_8)) {
            int code = MagmaToolsCli.run(new String[]{"--method","adjust","--families",
                    dir.resolve("inputs/manifest.tsv").toString(),"--comparison","le","--out",out.toString()}, log, log);
            assertEquals(0, code, bytes.toString(UTF_8));
        }
        check(out,"f","A","gene","A","P",2.5e-6,"fixed",2,2.5e-6,null,true);
        check(out,"f","A","gene","B","P",.05,"fixed",2,2.5e-6,null,false);
    }
}
