/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class MissenseVotesTest {
    @TempDir Path dir;
    private static final String COAST = "chrom\tpos\tgenomic_ref\tgenomic_alt\tgene\tanno\t"
            + "consequence\tSIFT\tPolyPhen\tLoF\ttranscript\n";
    private static final String TALLY = "genome_build\tchrom\tpos\tref\talt\ttranscript\t"
            + "sift\tpolyphen\talphamissense_score\talphamissense_class\n";
    private static final String KEY = "GRCh38\t3\t100\tA\tG\tNM_000001.1\t";
    private static final String GOOD = KEY + "0.05\t0.85\t0.9\tlikely_pathogenic\n";
    private static final String[] CUTS = {"--sift-max","0.05","--polyphen-min","0.85"};

    private Path input(String name, String data) throws IOException {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var gz = new GZIPOutputStream(Files.newOutputStream(path))) {
                gz.write(data.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, data);
        return path;
    }

    private Path run(int expected, String mode, Path file, String build, String dest, String... options) {
        Path output = dir.resolve(dest);
        var args = new ArrayList<>(List.of(mode,"--input",file.toString(),"--build",build,"--out",output.toString()));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer)) {
            assertEquals(expected, MissenseVotes.run(args.toArray(String[]::new),log,log), buffer.toString());
        }
        return output;
    }

    private void rejected(int code, String mode, Path file, String build, String dest, String... options)
            throws IOException {
        Path output = run(code, mode, file, build, dest, options);
        String reason = Files.readString(output.resolve("WARNINGS.md"));
        assertTrue(reason.contains(code == 3 ? "SKIP3" : "FAIL2"), reason);
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        assertFalse(Files.exists(output.resolve("rows.tsv")));
        assertFalse(Files.exists(output.resolve("masks.tsv")));
    }

    private List<String> column(Path dir, String name) throws IOException {
        var lines = Files.readAllLines(dir.resolve("rows.tsv"));
        var fields = Arrays.asList(lines.get(0).split("\t",-1));
        assertTrue(fields.contains(name), fields.toString());
        int i = fields.indexOf(name);
        return lines.stream().skip(1).map(s -> s.split("\t",-1)[i]).toList();
    }

    @Test void coastRanksPerAlleleAndGeneIncludingDiscordanceAndTies() throws Exception {
        // The supplied anno column is an external comparison, never an input to the decision.
        String benign = "missense_variant\ttolerated_low_confidence(0.8)\tbenign(0.02)\t\tT1\n";
        String damaging = "missense_variant\tdeleterious_low_confidence(0.01)\tpossibly_damaging(0.6)\t\tT1\n";
        String discordant = "missense_variant\tdeleterious(0.01)\tbenign(0.05)\t\tT2\n";
        String first = "chr1\t10\tA\tG\tG1\t0\t";
        String second = "chr1\t10\tA\tG\tG2\t3\t";
        Path file = input("annotations.tsv", COAST + first + benign + second + discordant
                + first + damaging + "chr1\t10\tA\tC\tG1\t2\t" + benign
                + second + "missense_variant\t\tprobably_damaging(0.99)\t\tT3\n"
                + first + damaging);
        Path out = run(0,"coast",file,"GRCh38","rank");
        assertEquals(List.of("2","3","4","5","6","7"),column(out,"source_line"));
        assertEquals(List.of("1","0","2","1","0","2"),column(out,"anno"));
        var masks = Files.readAllLines(out.resolve("masks.tsv"));
        assertEquals("chrom\tpos\tgenomic_ref\tgenomic_alt\tgene\tanno\ttranscripts\ttop_ties",masks.get(0));
        assertEquals(4,masks.size());
        assertEquals(Set.of("chr1\t10\tA\tG\tG1\t2\t3\t2", "chr1\t10\tA\tG\tG2\t0\t2\t2",
                "chr1\t10\tA\tC\tG1\t1\t1\t1"),new HashSet<>(masks.subList(1,4)));
    }

    @Test void coastRequiresHighConfidenceForTruncationAndChecksCompoundTerms() throws Exception {
        String head = COAST.replace("\tanno", "");
        String key = "chr2\t20\tC\tT\tG1\t";
        Path file = input("coast.tsv.gz", head
                + key + "stop_gained\t\t\tLC\tT1\n"
                + key + "missense_variant&splice_region_variant\tdeleterious(0)\tprobably_damaging(1)\t\tT2\n"
                + key + "splice_acceptor_variant&intron_variant\t\t\tHC\tT3\n"
                + key + "synonymous_variant\t\t\t\tT4\n"
                + key + "missense_variant\ttolerated(0.8)\tpossibly_damaging(0.7)\t\tT5\n");
        Path out = run(0,"coast",file,"GRCh37","compound");
        assertEquals(List.of("0","2","3","0","0"),column(out,"anno"));
        assertEquals("chr2\t20\tC\tT\tG1\t3\t5\t1",Files.readAllLines(out.resolve("masks.tsv")).get(1));
    }

    @Test void tallyKeepsDuplicateRowsAndUsesInclusiveDecimalCutoffs() throws Exception {
        Path file = input("scores.tsv.gz",TALLY + GOOD + GOOD
                + KEY + "0.0500000000000000001\t0.8499999999999999999\t0.1\tlikely_benign\n"
                + KEY + "0.1\t0.99\t0.5\tambiguous\n"
                + KEY + "-\t-\t-\t-\n"
                + KEY + "0\t-\t0.1\tlikely_benign\n");
        Path out = run(0,"tally",file,"GRCh38","votes",CUTS);
        assertEquals(List.of("2","3","4","5","6","7"),column(out,"source_line"));
        assertEquals(List.of("3","3","0","1","0","1"),column(out,"positive"));
        assertEquals(List.of("0","0","0","1","3","1"),column(out,"unknown"));
        assertEquals(List.of("3","3","0","2","3","2"),column(out,"max_positive"));
    }

    @Test void tallyUsesChosenThresholdsWithoutOptionalAlphaMissenseScore() throws Exception {
        Path file = input("short.tsv", TALLY.replace("\talphamissense_score","")
                + KEY.replace("GRCh38","GRCh37") + "0.1\t0.8\tlikely_benign\n");
        Path changed = run(0,"tally",file,"GRCh37","changed","--sift-max","0.1","--polyphen-min","0.8");
        assertEquals(List.of("2"),column(changed,"positive"));
        assertEquals(List.of("0"),column(run(0,"tally",file,"GRCh37","original",CUTS),"positive"));
    }

    @Test void malformedSiftLabelRollsBackPartialOutput() throws Exception {
        String prefix = "chr1\t10\tA\tG\tG1\t2\tmissense_variant\t";
        Path file = input("labels.tsv", COAST + prefix + "deleterious(0.01)\tprobably_damaging(1)\t\tT1\n"
                + prefix + "damaging(0.01)\tprobably_damaging(1)\t\tT2\n");
        rejected(2,"coast",file,"GRCh38","badLabel");
    }

    @Test void invalidBuildAndMismatchedAssemblyFail() throws Exception {
        Path file = input("scores.tsv",TALLY + GOOD);
        rejected(2,"tally",file,"hg38","wrongBuild",CUTS);
        rejected(2,"tally",file,"GRCh37","mixed",CUTS);
    }

    @Test void badScoresAndCutoffsCannotBeMissingVotes() throws Exception {
        int i = 0;
        for (String pair : List.of("-0.01\t1","0\t1.0000000000000000001","NaN\t0.1","0.3\tInfinity")) {
            Path file = input("bad.tsv",TALLY + GOOD + KEY + pair + "\t0.1\tlikely_benign\n");
            rejected(2,"tally",file,"GRCh38","score" + i++,CUTS);
        }
        rejected(2,"tally",input("good.tsv",TALLY + GOOD),"GRCh38","cut","--sift-max","1.01","--polyphen-min","1");
    }

    @Test void missingAndHeaderOnlyInputsSkip() throws Exception {
        rejected(3,"coast",dir.resolve("absent.tsv"),"GRCh38","absent");
        rejected(3,"coast",input("empty.tsv",COAST),"GRCh38","noTranscripts");
        rejected(3,"tally",input("emptyScores.tsv",TALLY),"GRCh38","noScores",CUTS);
    }

    @Test void existingOutputRemainsIntact() throws Exception {
        Path file = input("scores.tsv",TALLY + GOOD);
        Path rows = run(0,"tally",file,"GRCh38","out",CUTS).resolve("rows.tsv");
        byte[] before = Files.readAllBytes(rows);
        run(2,"tally",file,"GRCh38","out","--sift-max","0.01","--polyphen-min","1");
        assertArrayEquals(before,Files.readAllBytes(rows));
    }
}
