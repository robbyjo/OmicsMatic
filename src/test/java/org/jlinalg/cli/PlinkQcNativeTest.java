/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PlinkQcNativeTest {
    @TempDir Path root;

    // Eight samples. The first four are controls according to the explicit roster,
    // deliberately opposite to the FAM phenotype. S3 and S7 have an unsampled parent.
    private void panel(String... calls) throws Exception {
        var fam = new StringBuilder();
        var roster = new StringBuilder("fid\tiid\tinclude\tgroup\n");
        for (int i = 0; i < 8; i++) {
            String father = i % 4 == 3 ? "father" + i : "0";
            fam.append("F S").append(i).append(" ").append(father)
                    .append(" 0 1 ").append(i < 4 ? "2\n" : "1\n");
            roster.append("F\tS").append(i).append("\tyes\t").append(i < 4 ? "control\n" : "case\n");
        }
        Files.writeString(root.resolve("in.fam"), fam);
        Files.writeString(root.resolve("samples.tsv"), roster);
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c, 0x1b, 1});
        for (int v = 0; v < calls.length; v++) {
            assertEquals(8, calls[v].length());
            bim.append(v < 2 ? 1 : 2).append(" v").append(v).append(" 0 ").append(101 + v).append(" A G\n");
            for (int offset : new int[]{0, 4}) {
                int packed = 0;
                for (int i = 0; i < 4; i++) {
                    int code = switch (calls[v].charAt(offset + i)) {
                        case '0' -> 3;
                        case '1' -> 2;
                        case '2' -> 0;
                        case '.' -> 1;
                        default -> throw new AssertionError("Unknown hard call");
                    };
                    packed |= code << (2 * i);
                }
                bed.write(packed);
            }
        }
        Files.writeString(root.resolve("in.bim"), bim);
        Files.write(root.resolve("in.bed"), bed.toByteArray());
    }

    private Path run(int code, String name, String... overrides) throws Exception {
        Path out = root.resolve(name);
        var options = new LinkedHashMap<String,String>();
        options.put("task", "qc");
        options.put("engine", "native");
        options.put("bfile", root.resolve("in").toString());
        options.put("samples", root.resolve("samples.tsv").toString());
        options.put("out", out.toString());
        options.put("genome-build", "GRCh38");
        options.put("chromosome-scope", "autosomes");
        options.put("qc-order", "samples-then-variants");
        options.put("unresolved-alleles", "exclude");
        options.put("maximum-sample-missing", ".5");
        options.put("maximum-variant-missing", ".5");
        options.put("minimum-maf", "0");
        options.put("minimum-mac", "1");
        options.put("frequency-population", "all");
        options.put("hwe-mode", "off");
        options.put("final-check", "fail");
        for (int i = 0; i < overrides.length; i += 2) options.put(overrides[i], overrides[i+1]);
        var args = new ArrayList<String>();
        args.add("plink-tools");
        options.forEach((key,value) -> { args.add("--" + key); args.add(value); });
        var bytes = new ByteArrayOutputStream();
        int status;
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            status = JLinAlgCli.run(args.toArray(String[]::new), log, log);
        }
        String message = bytes.toString(StandardCharsets.UTF_8);
        if (Files.exists(out.resolve("WARNINGS.md"))) message += Files.readString(out.resolve("WARNINGS.md"));
        assertEquals(code, status, message);
        for (String ext : List.of("bed","bim","fam"))
            assertEquals(code == 0, Files.isRegularFile(out.resolve("genotypes." + ext)), name + " " + ext);
        return out;
    }

    private List<Map<String,String>> table(Path out, String name) throws Exception {
        var lines = Files.readAllLines(out.resolve(name + ".tsv"));
        String[] header = lines.get(0).split("\t", -1);
        var results = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] cells = line.split("\t", -1);
            assertEquals(header.length, cells.length, line);
            var row = new LinkedHashMap<String,String>();
            for (int i = 0; i < cells.length; i++) row.put(header[i], cells[i]);
            results.add(row);
        }
        return results;
    }

    private Map<String,String> find(Path out, String name, String field, String value) throws Exception {
        var matches = table(out, name).stream().filter(row -> value.equals(row.get(field))).toList();
        assertEquals(1, matches.size(), name + " " + value);
        return matches.get(0);
    }

    private Map<String,String> sample(Path out, String id) throws Exception {
        return find(out, "sample-decisions", "iid", id);
    }

    private Map<String,String> variant(Path out, String id) throws Exception {
        return find(out, "variant-decisions", "variant", id);
    }

    @Test void chromosomeAndPanelThresholdsAreInclusiveAndIndependent() throws Exception {
        panel("...20112", "0.120112", "01.20112", "01120112");
        Path baseline = run(0, "baseline");
        assertEquals(8, Files.readAllLines(baseline.resolve("genotypes.fam")).size());
        Path out = run(0, "both", "maximum-chromosome-sample-missing", ".5");
        assertEquals("true", sample(out, "S0").get("retained"));
        assertEquals("true", sample(out, "S2").get("retained"));
        assertEquals("false", sample(out, "S1").get("retained"));
        assertEquals("CHROMOSOME_MISSINGNESS", sample(out, "S1").get("decision"));
        assertEquals("2", sample(out, "S1").get("decision_missing"));
        assertEquals("4", sample(out, "S1").get("decision_opportunities"));
        var report = Files.readAllLines(out.resolve("chromosome-missingness.tsv"));
        assertEquals("stage\tchromosome\tfid\tiid\tmissing\topportunities\tfailed", report.get(0));
        assertTrue(report.contains("decision\t1\tF\tS0\t1\t2\tfalse"));
        assertTrue(report.contains("decision\t1\tF\tS1\t2\t2\ttrue"));
        assertTrue(report.contains("final\t2\tF\tS2\t1\t2\tfalse"));
        assertFalse(report.stream().anyMatch(r -> r.startsWith("final\t") && r.contains("\tS1\t")));
        assertEquals(7, Files.readAllLines(out.resolve("genotypes.fam")).size());
        Path strict = run(0, "stricter-panel", "maximum-chromosome-sample-missing", ".5",
                "maximum-sample-missing", ".25");
        assertEquals("true", sample(strict, "S0").get("retained"));
        assertEquals("false", sample(strict, "S2").get("retained"));
        assertEquals("SAMPLE_MISSINGNESS", sample(strict, "S2").get("decision"));
    }

    @Test void droppedChromosomeStopsScreeningSamplesOnlyInVariantsFirstOrder() throws Exception {
        panel(".0000000", ".2222222", "01120112", "21012101");
        Path first = run(0, "samples-first", "maximum-chromosome-sample-missing", ".5");
        Path second = run(0, "variants-first", "maximum-chromosome-sample-missing", ".5",
                "qc-order", "variants-then-samples");
        assertEquals("CHROMOSOME_MISSINGNESS", sample(first, "S0").get("decision"));
        assertEquals("true", sample(second, "S0").get("retained"));
        assertEquals("2", sample(second, "S0").get("decision_opportunities"));
        assertEquals("false", variant(second, "v0").get("retained"));
        assertEquals("false", variant(second, "v1").get("retained"));
        var report = table(second, "chromosome-missingness");
        assertTrue(report.stream().anyMatch(r -> "decision".equals(r.get("stage")) && "S0".equals(r.get("iid"))));
        assertTrue(report.stream().allMatch(r -> "2".equals(r.get("chromosome"))));
        assertEquals(2, Files.readAllLines(second.resolve("genotypes.bim")).size());
    }

    @Test void finalCheckDetectsChangedChromosomeDenominatorWhenPanelStillPasses() throws Exception {
        panel(".1120112", "00000000", "01120112", "01120112");
        Path warn = run(0, "warn", "maximum-chromosome-sample-missing", ".5", "final-check", "warn");
        var report = Files.readAllLines(warn.resolve("chromosome-missingness.tsv"));
        assertTrue(report.contains("decision\t1\tF\tS0\t1\t2\tfalse"));
        assertTrue(report.contains("final\t1\tF\tS0\t1\t1\ttrue"));
        var person = sample(warn, "S0");
        assertEquals("true", person.get("retained"));
        assertEquals("true", person.get("final_threshold_failure"));
        assertEquals("1", person.get("final_missing"));
        assertEquals("3", person.get("final_opportunities"));
        assertFalse(table(warn, "final-threshold-violations").isEmpty());
        assertTrue(Files.readString(warn.resolve("WARNINGS.md")).contains("final-check"));
        Path failed = run(2, "fail", "maximum-chromosome-sample-missing", ".5");
        assertFalse(Files.readString(failed.resolve("WARNINGS.md")).isBlank());
    }

    private Path hwe(String name, String mode, String cutoff, String population,
                     String founders, String frequency, String... options) throws Exception {
        var args = new ArrayList<>(List.of("hwe-mode",mode,"hwe-p",cutoff,"hwe-population",population,
                "hwe-founders",founders,"hwe-unreportable","exclude","frequency-population",frequency));
        args.addAll(List.of(options));
        return run(0, name, args.toArray(String[]::new));
    }

    @Test void frequencyAndHweReferencesAreSeparateFromRetention() throws Exception {
        // v1's only minor allele is carried by the nonfounder S3.
        panel("01120112", "00010000", "01120112");
        Path all = hwe("all", "exact", ".001", "all", "all", "all");
        Path controls = hwe("controls", "exact", ".001", "controls", "founders", "all");
        Path founders = hwe("founders", "exact", ".001", "controls", "all", "founders");
        assertEquals("8", variant(all, "v0").get("hwe_ref_called"));
        assertEquals("3", variant(controls, "v0").get("hwe_ref_called"));
        assertEquals("16", variant(controls, "v0").get("frequency_ref_allele_observations"));
        assertEquals("4", variant(founders, "v0").get("hwe_ref_called"));
        assertEquals("12", variant(founders, "v0").get("frequency_ref_allele_observations"));
        assertEquals("true", variant(all, "v1").get("retained"));
        assertEquals("false", variant(founders, "v1").get("retained"));
        assertEquals(8, Files.readAllLines(founders.resolve("genotypes.fam")).size());
        assertTrue(Files.readString(founders.resolve("genotypes.fam")).contains("father3"));
    }

    @Test void exactMidpAndKeepFewHetUseExplicitControlCounts() throws Exception {
        // Two homozygotes of each kind and zero heterozygotes among controls.
        // Conditional probabilities for 0, 2 and 4 heterozygotes are 6, 48 and 16 over 70.
        panel("00221111", "01120112", "01120112");
        Path exact = hwe("exact", "exact", ".06", "controls", "all", "all");
        Path midp = hwe("midp", "midp", ".06", "controls", "all", "all");
        assertEquals("true", variant(exact, "v0").get("retained"));
        assertEquals("false", variant(midp, "v0").get("retained"));
        assertEquals(6.0/70, Double.parseDouble(variant(exact, "v0").get("hwe_raw_p")), 1e-6);
        assertEquals(3.0/70, Double.parseDouble(variant(midp, "v0").get("hwe_raw_p")), 1e-6);
        Path kept = hwe("keep", "exact", ".1", "controls", "all", "all",
                "hwe-k","0","hwe-keep-fewhet","yes");
        assertEquals("true", variant(kept, "v0").get("retained"));
    }

    @Test void allSamplesFailingCannotYieldAFilteredPanel() throws Exception {
        panel("........", "........", "01120112", "01120112");
        run(2, "none", "maximum-chromosome-sample-missing", ".5");
    }

    @Test void invalidChromosomeThresholdsFailWithoutPublishingGenotypes() throws Exception {
        panel("01120112","01120112");
        int i = 0;
        for (String cutoff : List.of("NaN", "-.01", "1.01"))
            run(2, "invalid-" + i++, "maximum-chromosome-sample-missing", cutoff);
    }
}
