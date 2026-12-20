/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HumanFragmentExportTest {
    private static final String HEADER = "scannum\tprecursor_neutral_mass\tretention_time\tcharge\tion_mobility"
            + "\tcompensation_voltage\thit_rank\tpeptide\tpeptide_prev_aa\tpeptide_next_aa\tproteins"
            + "\tnum_matched_ions\ttot_num_ions\tcalc_neutral_pep_mass\tmassdiff\tnum_tol_term"
            + "\tnum_missed_cleavages\tmodification_info\thyperscore\tnextscore\texpectscore\tbest_locs"
            + "\tscore_without_delta_mass\tbest_score_with_delta_mass\tsecond_best_score_with_delta_mass"
            + "\tdelta_score\tlocalization_scores\tfragments\tfragment_intensities\n";

    @TempDir Path root;
    private final Map<String,Long> totals = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private String row(String... replacements) {
        String[] fields = {"2","794.389893","0.005869","2","-1","0","1","ASIPGPPR","K","W","sample",
                "5","14","793.444580","0.945313","2","0","","12.811000","11.204000","1.885733e+00",
                "","","","","","","nterm3^1;nterm5^1;cterm1^1;cterm2^1;cterm4^1;",
                "100.00;66.94;15.94;100.00;66.94;"};
        var names = Arrays.asList(HEADER.strip().split("\t"));
        for (int i = 0; i < replacements.length; i += 2) fields[names.indexOf(replacements[i])] = replacements[i + 1];
        return String.join("\t", fields) + "\n";
    }

    private List<Map<String,String>> run(String data) throws IOException {
        Path file = Files.writeString(root.resolve("input.tsv"), data);
        HumanFragmentExport.run(file, root, totals, warnings);
        List<String> lines = Files.readAllLines(root.resolve("export.tsv"));
        String[] header = lines.get(0).split("\t", -1);
        var records = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(header.length, fields.length);
            var record = new HashMap<String,String>();
            for (int i = 0; i < header.length; i++) assertNull(record.put(header[i], fields[i]));
            records.add(record);
        }
        return records;
    }

    @Test void twoSeriesUseFactorialsAndRoundedFragmentIntervals() throws IOException {
        var r = run(HEADER + row()).get(0);
        double score = Math.log(2 * 6 * 166.94 * 182.88);
        assertEquals("OK", r.get("direct_status"));
        assertEquals(score, Double.parseDouble(r.get("direct_score")), 1e-12);
        assertEquals(score, Double.parseDouble(r.get("empirical_score")), 1e-12);
        assertEquals(Math.log(12 * 166.93 * 182.865), Double.parseDouble(r.get("empirical_low")), 1e-12);
        assertEquals(Math.log(12 * 166.95 * 182.895), Double.parseDouble(r.get("empirical_high")), 1e-12);
        assertEquals("hyperscore", r.get("reference_field"));
        assertEquals("true", r.get("within_bounds"));
        assertEquals("", r.get("localization_max"));
        assertEquals("", r.get("localization_agrees"));
        assertEquals(1L, totals.get("direct_scores"));
    }

    @Test void countDisagreementsAndUnshiftedScoresRemainSeparateFromLocalization() throws IOException {
        String localized = row("scannum","4619","peptide","LAADDFR","num_matched_ions","4","tot_num_ions","12",
                "hyperscore","7.928000","best_locs","LAADDfr","score_without_delta_mass","4.461392",
                "best_score_with_delta_mass","7.928752","second_best_score_with_delta_mass","7.563777",
                "delta_score","0.364975","localization_scores","L(0.44)A(0.44)A(3.91)D(7.56)D(6.43)F(7.93)R(7.93)",
                "fragments","nterm2^1;nterm3^1;","fragment_intensities","23.47;19.83;");
        var records = run(HEADER + localized + row());
        var r = records.get(0);
        assertEquals("4619", r.get("scannum"));
        assertEquals("2", records.get(1).get("scannum"));
        assertEquals("false", r.get("count_agrees"));
        assertEquals("2", r.get("exported_ions"));
        assertEquals("4", r.get("num_matched_ions"));
        assertEquals("MISSING_Y", r.get("direct_status"));
        assertEquals("", r.get("direct_score"));
        assertEquals(Math.log(2 * 43.30), Double.parseDouble(r.get("empirical_score")), 1e-12);
        assertEquals("score_without_delta_mass", r.get("reference_field"));
        assertEquals("true", r.get("within_bounds"));
        assertEquals("true", r.get("localization_agrees"));
        assertEquals(1L, totals.get("count_disagreements"));
        assertEquals(1L, totals.get("localized"));
        assertEquals(1L, totals.get("missing_y"));
    }

    @Test void distinguishScoreDisagreementFromLocalizationDisagreement() throws IOException {
        String example = row("scannum","6830","peptide","TAGASNAR","hyperscore","7.568000","best_locs","TAGAsnAR",
                "score_without_delta_mass","6.436416","best_score_with_delta_mass","7.568131",
                "second_best_score_with_delta_mass","6.082950","delta_score","1.485182",
                "localization_scores","T(5.17)A(5.57)G(6.08)A(6.08)S(7.57)N(7.57)A(5.72)R(2.35)",
                "fragments","nterm2^1;nterm3^1;nterm4^1;cterm1^1;cterm2^1;",
                "fragment_intensities","1.67;3.74;2.02;19.21;23.01;");
        var r = run(HEADER + example + example.replace("7.568000", "8.000000").replace("6830\t", "6831\t"));
        assertEquals("false", r.get(0).get("within_bounds"));
        assertEquals("true", r.get(0).get("localization_agrees"));
        assertEquals("false", r.get(1).get("localization_agrees"));
        assertEquals(2L, totals.get("outside_bounds"));
        assertEquals(1L, totals.get("localization_disagreements"));
    }

    @Test void lowPositiveSignalsRetainDirectScoreAndMissingPairsStayBlank() throws IOException {
        var data = run(HEADER + row("fragments","nterm1^2;cterm1^1;","fragment_intensities","0.10;0.20;")
                + row("charge","3","fragments","cterm1^2;","fragment_intensities","0.30;")
                + row("hit_rank","2","fragments","","fragment_intensities",""));
        assertEquals(Math.log(0.02), Double.parseDouble(data.get(0).get("direct_score")), 1e-12);
        assertEquals(0, Double.parseDouble(data.get(0).get("empirical_score")));
        assertEquals("MISSING_B", data.get(1).get("direct_status"));
        assertEquals("NO_MATCH", data.get(2).get("direct_status"));
        assertEquals("", data.get(2).get("direct_score"));
        assertEquals(3L, totals.get("rows"));
        assertEquals(1L, totals.get("no_match"));
    }

    @Test void rejectMalformedArraysAndPartialLocalizationWithoutPartialResults() {
        for (String broken : List.of(row(), row("scannum","0"), row("charge","0"), row("hit_rank","0"),
                row("score_without_delta_mass","1.0"), row("localization_scores","S(0.02)"),
                row("fragment_intensities","1.00;"), row("fragments","nterm2^1","fragment_intensities","2.00"),
                row("fragments","nterm2^1;nterm2^1;","fragment_intensities","2.00;1.00;"),
                row("fragments","nterm3^1;","fragment_intensities","3.0;"),
                row("fragments","cterm1^1;","fragment_intensities","NaN;"),
                row("fragments","nterm0^1;","fragment_intensities","1.00;"),
                row("fragments","cterm1^3;","fragment_intensities","1.00;"),
                row("fragments","cterm8^1;","fragment_intensities","1.00;"),
                row("fragments","b2;","fragment_intensities","1.00;"),
                row("hyperscore","NaN"))) {
            String input = HEADER + row("scannum","1") + broken;
            if (broken.equals(row())) input = HEADER + row() + row();
            String invalid = input;
            assertThrows(IOException.class, () -> run(invalid));
            assertFalse(Files.exists(root.resolve("export.tsv")));
            assertTrue(totals.isEmpty());
        }
        assertThrows(IOException.class, () -> run(HEADER.replace("nextscore", "other")));
    }

    @Test void emptyTableHasAllCounters() throws IOException {
        assertTrue(run(HEADER).isEmpty());
        assertEquals(14, totals.size());
        assertTrue(totals.values().stream().allMatch(v -> v == 0));
    }
}
