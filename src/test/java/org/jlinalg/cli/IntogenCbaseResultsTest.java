/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenCbaseResultsTest {
    @TempDir Path root;
    private Path work, products, results, prep, estimates;
    private final List<String> warnings = new ArrayList<>();
    private static final String META = "InverseGamma(a,b): [a,b] =\t[1.20000004, 3.5]\n";
    private static final String HEADER = "gene\tp_pos\tq_pos\tmis_obs\tnon_obs\tsyn_obs\n";
    private static final String A = "GENEA\t5.000000e-01\t5.000000e-01\t1\t0\t2\n";
    private static final String B = "GENEB\t3.333333e-03\t6.666667e-03\t0\t1\t0\n";
    private static final String DATA = "GENEA\t4.333333\t0.333333\t1.333333\t1\t0\t2\t6\n"
            + "GENEB\t4.333333\t0.333333\t1.333333\t0\t1\t0\t6\n";

    @BeforeEach void fixture() throws IOException {
        work = Files.createDirectory(root.resolve("work"));
        products = Files.createDirectory(root.resolve("products"));
        results = Files.writeString(work.resolve("q_values_output.txt"),META+HEADER+A+B);
        prep = Files.writeString(work.resolve("output_data_preparation.txt"),DATA);
        estimates = Files.writeString(work.resolve("param_estimates_2.txt"),"1.200000e+00, 3.500000e+00, 4.710010, 2\n");
        Files.writeString(work.resolve("cohort.tsv"), "Gene\tmut_eff\tmut_nuc\tcontext\n"
                + "GENEA\tcoding-synon\tG\t0\nGENEB\tnonsense\tT\t4\nGENEA\tmissense\tT\t16\n"
                + "GENEA\tutr-3\tT\t1\nGENEA\tcoding-synon\tG\t0\nOR2TEST\tmissense\tC\t0\n");
    }

    private Map<String,Object> collect() throws IOException {
        return IntogenCbaseResults.collect(work,products,2,warnings);
    }

    private void rejects(String message) throws IOException {
        IOException e = assertThrows(IOException.class,this::collect);
        assertTrue(e.getMessage().contains(message),e::getMessage);
        try (var files = Files.list(products)) { assertEquals(0,files.count()); }
    }

    @Test void preservesOriginalNumbersAndOrderingAcrossRounding() throws IOException {
        Map<String,Object> summary = collect();
        assertEquals(2,summary.get("model"));
        assertEquals(2,summary.get("genes"));
        assertEquals(false,summary.get("fallback"));
        assertTrue(warnings.isEmpty());
        assertEquals(META,Files.readString(products.resolve("cbase-model.txt")));
        assertEquals(-1L,Files.mismatch(prep,products.resolve(prep.getFileName())));
        assertEquals(-1L,Files.mismatch(estimates,products.resolve(estimates.getFileName())));
        try (var in = new GZIPInputStream(Files.newInputStream(products.resolve("cbase.tsv.gz")))) {
            assertEquals(HEADER+A+B,new String(in.readAllBytes(),StandardCharsets.UTF_8));
        }
    }

    @Test void acceptsModelOneFallbackOnlyWithWarning() throws IOException {
        Files.writeString(results,META.replace("InverseGamma","Gamma")+HEADER+A+B);
        Files.writeString(work.resolve("param_estimates_1.txt"),"1.200000e+00, 3.500000e+00, 4.710010, 1\n");
        var summary = collect();
        assertEquals(true,summary.get("fallback"));
        assertEquals(1,summary.get("model"));
        assertEquals(2,summary.get("expected_model"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("model 1") && w.contains("model 2")));
    }

    @Test void supportsMixtureAndExplicitNumPyScalars() throws IOException {
        String first = "w Exp(t) + (1-w) InverseGamma(a,b): [a,b,t,w] =\t[np.float64(1.2), 3.5, 2.1, 0.3]\n";
        Files.writeString(results,first+HEADER+A+B);
        Files.writeString(work.resolve("param_estimates_4.txt"),"1.2, 3.5, 2.1, 0.3, 4.710010, 4\n");
        assertEquals(4,IntogenCbaseResults.collect(work,products,4,warnings).get("model"));
    }

    @Test void rejectsUnexpectedBurdenModel() {
        assertThrows(IOException.class,() -> IntogenCbaseResults.collect(work,products,6,warnings));
    }

    @Test void rejectsMismatchedParametersAndFailedFitSentinel() throws IOException {
        Files.writeString(estimates,"1.200001e+00, 3.500000e+00, 4.710010, 2\n");
        rejects("parameter");
        Files.writeString(estimates,"1.200000e+00, 3.500000e+00, 100000000000000000000.000000, 2\n");
        rejects("converging");
    }

    @Test void requiresCompleteOutputsAndMatchingGenes() throws IOException {
        Files.writeString(results,META+HEADER);
        rejects("empty");
        Files.writeString(results,META+HEADER+A);
        rejects("gene count");
        Files.writeString(results,META+HEADER+A+A);
        rejects("duplicate");
        Files.writeString(results,META+HEADER+A+B.stripTrailing());
        rejects("truncated");
        Files.writeString(results,META+HEADER+A+B);
        Files.writeString(prep,"");
        rejects("output_data_preparation.txt");
    }

    @Test void checksBothStagesAgainstCohortCounts() throws IOException {
        Files.writeString(results,META+HEADER+A+B.replace("\t0\t1\t0\n","\t0\t1\t1\n"));
        rejects("observed counts");
        Files.writeString(prep,DATA.replace("\t0\t1\t0\t6","\t0\t1\t1\t6"));
        rejects("observed counts");
    }

    @Test void rejectsNonfiniteAndOutOfBoundsValues() throws IOException {
        Files.writeString(results,META+HEADER+A+B.replace("3.333333e-03","nan"));
        rejects("numeric");
        Files.writeString(results,META+HEADER+A+B.replace("6.666667e-03","1.000002"));
        rejects("probability");
        Files.writeString(prep,DATA.replace("4.333333","-1.0"));
        rejects("expectation");
    }

    @Test void rejectsIncorrectAdjustmentEvenFarIntoTheTail() throws IOException {
        Files.writeString(results,META+HEADER+A+B.replace("3.333333e-03","1.000000e-20")
                .replace("6.666667e-03","2.000020e-20"));
        rejects("Benjamini-Hochberg");
    }
}
