/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NanoSeqNativeTest {
    @TempDir Path dir;
    private static final String HEADER = "chrom,chromStart,pyrsub,ismasked\n";
    private static final String VARIANTS = "chr1,10,ACA>A,0\nchr1,10,ACA>A,0\nchr1,10,ACA>G,0\n"
            + "chr1,11,ACC>T,1\nchr1,11,ACC>T,0\nchr1,12,ACC>A,1\n";
    private static final String BURDENS = "ismasked,isvariant,count\n0,0,3196\n0,1,2\n0,1,2\n1,0,20\n1,1,2\n";

    private static List<String> contexts() {
        List<String> contexts = new ArrayList<>();
        for (char a : "ACGT".toCharArray()) for (char b : "CT".toCharArray()) for (char c : "ACGT".toCharArray()) {
            contexts.add("" + a + b + c);
        }
        return contexts;
    }

    private String file(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content).toString();
    }

    private Map<String,String> inputs(List<String> order, String variants, String burdens) throws IOException {
        StringBuilder coverage = new StringBuilder("pyrcontext,ismasked,count\n");
        StringBuilder genome = new StringBuilder();
        for (String context : order) {
            coverage.append(context).append(",0,100\n");
            genome.append(context).append("\t100000\n");
        }
        return new HashMap<>(Map.of("variants", file("variants.csv", HEADER + variants),
                "contexts", file("contexts.csv", coverage.toString()), "burdens", file("burdens.csv", burdens),
                "genome-contexts", file("genome.tsv", genome.toString())));
    }

    private String[] find(String filename, String key) throws IOException {
        return Files.readAllLines(dir.resolve(filename)).stream().filter(l -> l.startsWith(key + "\t"))
                .findFirst().orElseThrow().split("\t", -1);
    }

    @Test void countsRepeatedObservationsInBurdenAndFirstUnmaskedSiteInSpectrum() throws Exception {
        var result = NanoSeqNative.burden(inputs(contexts(), VARIANTS, BURDENS), dir);
        assertEquals(6L, result.get("variant_rows"));
        assertEquals(4L, result.get("unmasked_variant_observations"));
        assertEquals(2L, result.get("unique_unmasked_substitutions"));
        assertEquals(List.of(), result.get("warnings"));
        var row = find("mut_burden.tsv", "observed");
        assertEquals(4, Long.parseLong(row[1]));
        assertEquals(3200, Long.parseLong(row[2]));
        assertEquals(4./3200, Double.parseDouble(row[3]));
        assertEquals(1.0898653736263255/3200, Double.parseDouble(row[4]), 1e-14);
        assertEquals(10.241588675403698/3200, Double.parseDouble(row[5]), 1e-14);
        assertEquals(4, Double.parseDouble(find("mut_burden.tsv", "corrected")[1]));
        assertEquals(97, Files.readAllLines(dir.resolve("trint_subs_obs_corrected.tsv")).size());
        assertEquals("1", find("trint_subs_obs_corrected.tsv", "ACA>A")[1]);
        assertEquals("1", find("trint_subs_obs_corrected.tsv", "ACA>G")[1]);
        assertEquals("0", find("trint_subs_obs_corrected.tsv", "ACC>T")[1]);
        assertEquals(2.20189425349085/3222, Double.parseDouble(find("obs_burdens.pre_vs_post_masking.tsv", "unmasked")[4]), 1e-14);
        assertEquals(13.059474022518685/3222, Double.parseDouble(find("obs_burdens.pre_vs_post_masking.tsv", "unmasked")[5]), 1e-14);
    }

    @Test void preservesOriginalPositionalGenomeCorrectionAndMaskedOpportunityExclusion() throws Exception {
        var order = contexts();
        Collections.swap(order, 0, 1);
        var options = inputs(order, VARIANTS, BURDENS);
        options.remove("genome-contexts");
        Files.writeString(Path.of(options.get("contexts")), "ACA,1,10000\n", java.nio.file.StandardOpenOption.APPEND);
        var result = NanoSeqNative.burden(options, dir);
        assertFalse(((List<?>) result.get("warnings")).isEmpty());
        // In the original R the first observed ACC is divided by the first reference entry (ACA).
        double[] genomic = {115415924,66550070,14381094,92058521,117976329,76401029,105094288,142651503,
                105547494,75238490,15801067,101628641,73791042,96335416,115950255,114180747,82414099,
                68090507,13621251,80004082,64915540,54055728,86012414,83421918,112085858,88336615,
                12630597,126566213,119020255,112827451,108406418,219915599};
        double genomeTotal = java.util.Arrays.stream(genomic).sum();
        assertEquals("ACC", Files.readAllLines(dir.resolve("trint_counts_and_ratio2genome.tsv")).get(1).split("\t")[0]);
        double accRatio = genomeTotal / (32 * genomic[0]);
        double acaRatio = genomeTotal / (32 * genomic[1]);
        assertEquals(accRatio, Double.parseDouble(find("trint_counts_and_ratio2genome.tsv", "ACC")[2]), 1e-14);
        assertEquals(3 / acaRatio + 1 / accRatio, Double.parseDouble(find("mut_burden.tsv", "corrected")[1]), 1e-14);
    }

    @Test void zeroObservationsAndUncoveredContextsPreserveUndefinedEstimates() throws Exception {
        var options = inputs(contexts(), "", "ismasked,isvariant,count\n0,0,3200\n");
        var status = NanoSeqNative.burden(options, dir);
        assertEquals(false, status.get("profile_tables_written"));
        assertFalse(Files.exists(dir.resolve("trint_subs_obs_corrected.tsv")));
        assertEquals("NA", find("mut_burden.tsv", "corrected")[4]);
        assertEquals(3.688879454113936/3200, Double.parseDouble(find("mut_burden.tsv", "observed")[5]), 1e-14);
        options.put("contexts", file("sparse.csv", "pyrcontext,ismasked,count\nACA,0,3200\n"));
        NanoSeqNative.burden(options, dir);
        assertEquals("NA", find("mut_burden.tsv", "corrected")[1]);
    }

    @Test void missingUnmaskedReferenceAndInvalidGenomicReferenceAreActionable() throws Exception {
        var options = inputs(contexts(), "", "ismasked,isvariant,count\n1,0,5\n");
        assertTrue(assertThrows(IOException.class, () -> NanoSeqNative.burden(options, dir)).getMessage().contains("unmasked reference"));
        options.put("burdens", file("recovery.csv", "ismasked,isvariant,count\n0,0,3200\n"));
        options.put("genome-contexts", file("bad.tsv", "ACA\t1\n"));
        assertTrue(assertThrows(IOException.class, () -> NanoSeqNative.burden(options, dir)).getMessage().contains("32"));
        assertFalse(Files.exists(dir.resolve("mut_burden.tsv")));
    }
}
