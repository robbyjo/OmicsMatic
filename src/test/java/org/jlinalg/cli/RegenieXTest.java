/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieXTest {
    @TempDir Path dir;
    private Path prefix, loco, phenotypes;
    private int samples;

    // Odd sample IDs are male. Male A1 count = 6 across five calls, female = 5 across six.
    private static final int[] G = {2,0,2,1,0,1,2,0,0,1,-1,2};
    private static final int[] CASE = {1,0,0,1,0,0,1,1,0,0,1,1};

    private record Marker(String chr, String id, int bp, int[] doses) {}

    @BeforeEach void setup() throws IOException {
        prefix = dir.resolve("study X");
        loco = dir.resolve("trait.loco");
        phenotypes = dir.resolve("traits.tsv");
        cohort(CASE);
        markers(new Marker("X", "x", 3000000, G));
    }

    private void cohort(int[] cases) throws IOException {
        samples = cases.length;
        StringBuilder fam = new StringBuilder(), header = new StringBuilder("FID_IID");
        StringBuilder traits = new StringBuilder("FID IID Q B\n");
        for (int i = 1; i <= samples; i++) {
            fam.append("F s").append(i).append(" 0 0 ").append(i % 2 == 1 ? 1 : 2).append(" -9\n");
            int j = samples - i + 1;
            header.append(" F_s").append(j);
            traits.append("F s").append(j).append(' ').append(j).append(' ').append(cases[j-1]).append('\n');
        }
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(phenotypes, traits);
        header.append('\n');
        for (int chr = 1; chr <= 23; chr++) header.append(chr).append(" 0".repeat(samples)).append('\n');
        Files.writeString(loco, header);
    }

    private void markers(Marker... list) throws IOException {
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c, 0x1b, 1});
        for (var marker : list) {
            bim.append(marker.chr()).append(' ').append(marker.id()).append(" 0 ")
                    .append(marker.bp()).append(" A C\n");
            assertEquals(samples, marker.doses().length);
            byte[] row = new byte[(samples + 3) / 4];
            for (int i = 0; i < samples; i++) {
                int bits = switch (marker.doses()[i]) {
                    case 2 -> 0;
                    case 1 -> 2;
                    case 0 -> 3;
                    case -1 -> 1;
                    default -> throw new AssertionError();
                };
                row[i / 4] |= (byte)(bits << (2 * (i % 4)));
            }
            bed.writeBytes(row);
        }
        Files.writeString(Path.of(prefix + ".bim"), bim);
        Files.write(Path.of(prefix + ".bed"), bed.toByteArray());
    }

    private Path run(int expected, String name, String method, String... options) {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", method, "--genotypes", prefix.toString(),
                "--phenotypes", phenotypes.toString(), "--phenotype-columns", method.equals("qt-java") ? "Q" : "B",
                "--loco", loco.toString(), "--out", out.toString()));
        var extra = List.of(options);
        if (!extra.contains("--allele-order")) args.addAll(List.of("--allele-order","last"));
        if (!extra.contains("--min-mac")) args.addAll(List.of("--min-mac","1"));
        args.addAll(extra);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, RegenieToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        for (String file : List.of("results.tsv","x-variants.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(file)), log.toString(UTF_8));
        if (expected != 0) assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"));
        return out;
    }

    private static Map<String,Map<String,String>> rows(Path dir, String table) throws IOException {
        var byId = new LinkedHashMap<String,Map<String,String>>();
        try (var csv = AnalysisFileSupport.open(dir.resolve(table + ".tsv"), "ID")) {
            for (var row : csv) {
                assertTrue(row.isConsistent());
                assertNull(byId.put(row.get("ID"), row.toMap()));
            }
        }
        return byId;
    }

    private static void check(Map<String,String> row, String field, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(field)), 1e-9, field + " in " + row);
    }

    private static void checkX(Path out, int observed, int males, double mac, double af, double mean)
            throws IOException {
        var row = rows(out, "results").get("x");
        assertEquals("23", row.get("CHROM"));
        check(row, "N", observed);
        check(row, "A1FREQ", af);
        var audit = rows(out, "x-variants").get("x");
        check(audit, "N_OBSERVED", observed);
        check(audit, "N_MALE", males);
        check(audit, "MAC", mac);
        check(audit, "A1FREQ", af);
        check(audit, "MEAN_DOSAGE", mean);
    }

    @Test void defaultCountsHaploidMacButUsesDiploidGenotypesForFrequencyAndScores() throws IOException {
        Path qt = run(0,"qt","qt-java","--genome-build","b38");
        checkX(qt,11,5,8,.5,1);
        // Centered g'g=8 and g'Q=-1 after imputing the missing male at 1. Q variance=13.
        var row = rows(qt,"results").get("x");
        check(row,"BETA",-1.0/8);
        check(row,"SE",Math.sqrt(13.0/8));
        Path bt = run(0,"bt","bt-java","--genome-build","b37","--skip-dosage-comp","false");
        checkX(bt,11,5,8,.5,1);
        // Six cases and no covariates. U=2, information=2.
        row = rows(bt,"results").get("x");
        check(row,"BETA",1);
        check(row,"SE",1 / Math.sqrt(2));
        check(row,"CHISQ",2);
    }

    @Test void uncompensatedDosageUsesOneSharedImputationMeanAndSeparateAlleleDenominator() throws IOException {
        Path qt = run(0,"qt","qt-java","--genome-build","b38","--skip-dosage-comp","true");
        checkX(qt,11,5,8,8.0/17,8.0/11);
        // g'g=46/11 and g'Q=69/11 after centering. The missing male gets 8/11.
        var row = rows(qt,"results").get("x");
        check(row,"BETA",1.5);
        check(row,"SE",Math.sqrt(13.0 * 11 / 46));
        Path bt = run(0,"bt","bt-java","--genome-build","b38","--skip-dosage-comp","true");
        checkX(bt,11,5,8,8.0/17,8.0/11);
        // Six cases. U=15/11, information=46/44.
        row = rows(bt,"results").get("x");
        check(row,"BETA",30.0/23);
        check(row,"SE",Math.sqrt(44.0/46));
    }

    @Test void alleleReversalPrecedesMaleHalving() throws IOException {
        Path out = run(0,"first","qt-java","--genome-build","b38","--skip-dosage-comp","true",
                "--allele-order","first");
        checkX(out,11,5,8,9.0/17,9.0/11);
        var row = rows(out,"results").get("x");
        assertEquals("A", row.get("ALLELE0"));
        assertEquals("C", row.get("ALLELE1"));
        // Reversal yields 1-g in males, 2-g in females. The pooled effect need not simply change sign.
        check(row,"BETA",-9.0/62);
        check(row,"SE",Math.sqrt(13.0 * 11 / 62));
    }

    @Test void chromosomeAliasesReuseOneAlignedPredictionVector() throws IOException {
        markers(new Marker("1","a",42,G), new Marker("X","x",3000000,G),
                new Marker("chrX","y",3000001,G), new Marker("23","z",3000002,G));
        // Header is reversed. s1 gets +0.5, s2 gets -0.5. Centered g'prediction = 1.
        Files.writeString(loco, Files.readString(loco).replace("\n23" + " 0".repeat(12) + "\n",
                "\n23" + " 0".repeat(10) + " -0.5 0.5\n"));
        Path out = run(0,"alias","qt-java","--genome-build","b38");
        var result = rows(out,"results");
        assertEquals(List.of("a","x","y","z"), new ArrayList<>(result.keySet()));
        check(result.get("a"),"BETA",-1.0/8);
        for (String id : List.of("x","y","z")) {
            assertEquals("23",result.get(id).get("CHROM"));
            check(result.get(id),"BETA",(-1 - Math.sqrt(13)) / 8);
        }
    }

    @Test void assemblyControlsBothInclusiveParEdges() throws IOException {
        int[] bp = {2699520,2699521,2781479,2781480,154931043,154931044,155701382,155701383};
        var list = new Marker[bp.length];
        for (int i = 0; i < bp.length; i++) list[i] = new Marker("23","x"+i,bp[i],G);
        markers(list);
        for (String build : List.of("b37","b38")) {
            Path out = run(0,build,"qt-java","--genome-build",build,"--skip-dosage-comp","true");
            var audit = rows(out,"x-variants");
            List<String> expected = build.equals("b37")
                    ? List.of("PAR1","NONPAR","NONPAR","NONPAR","NONPAR","PAR2","PAR2","PAR2")
                    : List.of("PAR1","PAR1","PAR1","NONPAR","NONPAR","NONPAR","NONPAR","PAR2");
            for (int i = 0; i < bp.length; i++) {
                var row = audit.get("x"+i);
                assertEquals(expected.get(i), row.get("REGION"));
                boolean nonPar = expected.get(i).equals("NONPAR");
                check(row,"MAC",nonPar ? 8 : 11);
                check(row,"A1FREQ",nonPar ? 8.0/17 : .5);
            }
        }
    }

    @Test void olderProfilesCountTheWholeChromosomeAsNonPar() throws IOException {
        markers(new Marker("X","x",300000,G));
        for (String profile : List.of("2.2.4","3.1.1","3.2.2","3.2.5","4.1.3")) {
            Path out = run(0,profile,"bt-java","--genome-build","b37","--x-profile",profile);
            var row = rows(out,"x-variants").get("x");
            boolean legacy = profile.equals("2.2.4") || profile.equals("3.1.1");
            assertEquals(legacy ? "LEGACY_X" : "PAR1", row.get("REGION"));
            check(row,"MAC",legacy ? 8 : 11);
            check(row,"A1FREQ",.5);
        }
    }

    @Test void sexSelectionPrecedesMissingPredictionChecks() throws IOException {
        Path female = run(0,"female","bt-java","--genome-build","b38","--sex-specific","female");
        checkX(female,6,0,5,5.0/12,5.0/6);
        Files.writeString(loco, Files.readString(loco).replace("\n23" + " 0".repeat(12) + "\n",
                "\n23" + " NA 0".repeat(6) + "\n"));
        Path male = run(0,"male","qt-java","--genome-build","b38","--sex-specific","male");
        checkX(male,5,5,2,.6,1.2);
        Path half = run(0,"male-half","qt-java","--genome-build","b38","--sex-specific","male",
                "--skip-dosage-comp","true");
        checkX(half,5,5,2,.6,.6);
        var full = rows(male,"results").get("x");
        var split = rows(half,"results").get("x");
        for (String key : List.of("BETA","SE"))
            check(split,key,2 * Double.parseDouble(full.get(key)));
        check(split,"CHISQ",Double.parseDouble(full.get("CHISQ")));
        run(2,"missing","qt-java","--genome-build","b38","--sex-specific","female");
    }

    @Test void unknownSexIsDiploidInCombinedAnalysisAndOnlyLegacyFemaleSelectionIncludesIt()
            throws IOException {
        Path fam = Path.of(prefix + ".fam");
        Files.writeString(fam, Files.readString(fam).replace("F s1 0 0 1 ", "F s1 0 0 0 "));
        checkX(run(0,"combined","qt-java","--genome-build","b37"),11,4,9,.5,1);
        checkX(run(0,"modern","qt-java","--genome-build","b37","--sex-specific","female"),
                6,0,5,5.0/12,5.0/6);
        checkX(run(0,"legacy","qt-java","--genome-build","b37","--sex-specific","female",
                "--x-profile","2.2.4"),7,0,7,.5,1);
    }

    @Test void heterozygousMaleContributesHalfACopyToMacAndRemainsInModel() throws IOException {
        int[] het = G.clone();
        het[0] = 1;
        markers(new Marker("X","x",3000000,het), new Marker("X","other",3000001,G));
        Path out = run(0,"het","qt-java","--genome-build","b38","--min-mac","7.5");
        checkX(out,11,5,7.5,10.0/22,10.0/11);
        check(rows(out,"x-variants").get("x"), "N_HET_MALE",1);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("male"));
        Path filtered = run(0,"filtered","qt-java","--genome-build","b38","--min-mac","8");
        assertEquals(Set.of("other"), rows(filtered,"results").keySet());
        var skipped = rows(filtered,"excluded").get("x");
        assertEquals("LOW_MAC", skipped.get("REASON"));
        check(skipped,"MAC",7.5);
    }

    @Test void differingPloidiesCannotRescueFixedAlternateAllele() throws IOException {
        int[] fixed = new int[12];
        Arrays.fill(fixed,2);
        markers(new Marker("X","fixed",3000000,fixed), new Marker("X","x",3000001,G));
        Path out = run(0,"fixed","bt-java","--genome-build","b38","--skip-dosage-comp","true");
        assertEquals(Set.of("x"), rows(out,"results").keySet());
        assertEquals("MONOMORPHIC", rows(out,"excluded").get("fixed").get("REASON"));
    }

    @Test void approximateFirthUsesFractionalMacBelowFiftyOnly() throws IOException {
        int[] cases = new int[112], full = new int[112];
        Arrays.fill(cases,0,34,1);
        Arrays.fill(cases,50,72,1);
        Arrays.fill(full,0,50,2);
        cohort(cases);
        Path fam = Path.of(prefix + ".fam");
        Files.writeString(fam, Files.readString(fam).replace(" 0 0 2 -9", " 0 0 1 -9"));
        int[] partial = full.clone();
        partial[49] = 1;
        markers(new Marker("X","rare",3000000,partial), new Marker("X","edge",3000001,full));
        Path out = run(0,"carriers","bt-java","--genome-build","b38","--correction","firth-approx",
                "--p-threshold","0.99","--approx-carriers","true");
        var audit = rows(out,"x-variants");
        check(audit.get("rare"),"MAC",49.5);
        check(audit.get("edge"),"MAC",50);
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains("carrier_restricted_attempts: 1"));
        var result = rows(out,"results");
        for (String id : List.of("rare","edge")) assertEquals("FIRTH_APPROX", result.get(id).get("CORRECTION"));
    }

    @Test void rejectsWrongOrAbsentAssemblyAndUnavailableModes() {
        run(2,"none","qt-java");
        run(2,"build","bt-java","--genome-build","b36");
        run(2,"stratum","qt-java","--genome-build","b38","--sex-specific","all");
        run(2,"unknown","qt-java","--genome-build","b38","--x-profile","3.0");
        run(2,"unsupported","bt-java","--genome-build","b37","--x-profile","3.2.5",
                "--skip-dosage-comp","true");
    }

    @Test void rejectsMalformedSexForX() throws IOException {
        Path fam = Path.of(prefix + ".fam");
        Files.writeString(fam, Files.readString(fam).replace("F s1 0 0 1 ", "F s1 0 0 NA "));
        run(2,"bad","qt-java","--genome-build","b37");
    }

    @Test void missingXPredictionCannotPublishPartialAutosomalOutput() throws IOException {
        markers(new Marker("1","first",10,G), new Marker("X","x",3000000,G));
        String text = Files.readString(loco);
        Files.writeString(loco, text.substring(0, text.indexOf("\n23 ") + 1));
        run(2,"partial","bt-java","--genome-build","b38");
        Files.delete(loco);
        run(3,"absent","qt-java","--genome-build","b38");
    }
    @Test void rejectNoncanonicalNumericAliases() throws IOException {
        markers(new Marker("023", "x", 3000000, G));
        run(2, "padded", "qt-java", "--genome-build", "b38");
        markers(new Marker("+23", "x", 3000000, G));
        run(2, "signed", "bt-java", "--genome-build", "b37");
    }
}
