/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class P042HrPathwayTest {
    @TempDir Path tmp;
    private static final String SCORES = "tumor_id\tprop\tpam50\n";
    private static final String PAIRS = "tumor_id\tsegments\tsnv\tind\tfsn\ttsb\tcnv\tpm\tdelly\tmelt\n";
    private static final String SEGMENTS = "#CHROM\tstart_pos\tend_pos\tmajCN\tminCN\n";
    private static final String LOH = "chr17\t100\t200\t1\t0\nchr13\t100\t200\t2\t0\n";
    private static final String VCF = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    private String pair(String id) throws IOException {
        Path folder = Files.createDirectories(tmp.resolve(id));
        Files.writeString(folder.resolve("segments.tsv"), SEGMENTS + LOH);
        var fields = new ArrayList<>(List.of(id, id + "/segments.tsv"));
        for (String name : List.of("snv","ind","fsn","tsb","cnv","pm","delly","melt")) {
            String path = id + "/" + name + ".vcf";
            fields.add(path);
            Files.writeString(tmp.resolve(path), VCF);
        }
        return String.join("\t", fields) + "\n";
    }

    private void events(String id, String kind, String text) throws IOException {
        Files.writeString(tmp.resolve(id).resolve(kind + ".vcf"), VCF + text);
    }

    private static String snv(String chromosome, int position, String gene) {
        return chromosome + "\t" + position + "\t.\tG\tA\t.\tPASS\tCSQ=A|missense_variant|HIGH|" + gene + ";\n";
    }

    private static String germline(int position) {
        String[] csq = new String[113];
        Arrays.fill(csq, "");
        csq[0] = "A";
        csq[1] = "missense_variant";
        csq[2] = "HIGH";
        csq[3] = "BRCA1";
        csq[112] = "Pathogenic";
        return "chr17\t" + position + "\t.\tG\tA\t.\tPASS\tCSQ=" + String.join("|", csq)
                + ";G_ACMG_class=pathogenic;\n";
    }

    private Path run(int expected, String scores, String pairs) throws IOException {
        Path out = Files.createTempDirectory(tmp, "run-").resolve("new");
        Path scorePath = Files.writeString(tmp.resolve("scores.tsv"), SCORES + scores);
        Path pairPath = Files.writeString(tmp.resolve("pairs.tsv"), PAIRS + pairs);
        String[] args = {"hr-pathway", "--scores", scorePath.toString(), "--pairs", pairPath.toString(),
                "--out", out.toString()};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, P042SomaticQcCli.run(args, stream, stream), log::toString);
        }
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertFalse(warnings.isBlank());
        if (expected != 0) {
            String token = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(token), log::toString);
            assertTrue(warnings.contains(token), warnings);
            assertFalse(Files.exists(out.resolve("work")));
        }
        for (String table : List.of("samples.tsv", "genes.tsv", "subtype.tsv", "events.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(table)), table);
        return out;
    }

    private static List<String> rows(Path out, String name, String header) throws IOException {
        var lines = Files.readAllLines(out.resolve(name));
        assertEquals(header, lines.get(0));
        return lines.subList(1, lines.size());
    }

    private static String[] sample(Path out, String id) throws IOException {
        var data = rows(out, "samples.tsv", "tumor_id\tprop\tpam50\thrd\tgermline\tsomatic\tselected_source");
        var hits = data.stream().filter(s -> s.startsWith(id + "\t")).toList();
        assertEquals(1, hits.size(), data::toString);
        String[] row = hits.get(0).split("\t", -1);
        assertEquals(7, row.length);
        return row;
    }

    private static List<String> genes(Path out) throws IOException {
        return rows(out, "genes.tsv", "source\tgene\ttype\ttumors");
    }

    @Test void bothLohBoundariesCountAndEventsWithoutLohRemainInAudit() throws IOException {
        String pairs = pair("left") + pair("right") + pair("diploid");
        events("left", "snv", snv("chr17", 100, "BRCA1"));
        events("right", "snv", snv("chr17", 200, "BRCA1"));
        events("diploid", "snv", snv("chr17", 201, "BRCA1"));
        Files.writeString(tmp.resolve("diploid/segments.tsv"), SEGMENTS + LOH + "chr17\t201\t300\t1\t1\n");
        Path out = run(0, "right\t0.31\tLumA\nleft\t0.60\tLumB\ndiploid\t0.55\tBasal\n", pairs);
        for (String tumor : List.of("left","right")) {
            var row = sample(out, tumor);
            assertEquals("BRCA1", row[5]);
            assertEquals("somatic", row[6]);
        }
        assertEquals("NA", sample(out,"diploid")[5]);
        assertTrue(genes(out).contains("somatic\tBRCA1\tPM\t2"));
        assertEquals(4, Files.readAllLines(out.resolve("events.tsv")).size());
    }

    @Test void strictlyGreaterHrdCutoffAndSubtypeOnlyExclusions() throws IOException {
        String pairs = pair("equal") + pair("above") + pair("normal") + pair("unknown");
        events("equal","snv",snv("chr17", 150, "BRCA1"));
        events("above","snv",snv("chr17", 150, "BRCA1"));
        Path out = run(0, "equal\t0.20\tLumA\nabove\t0.20001\tLumA\nnormal\t0.50\tNormal\n"
                + "unknown\t0.10\tNA\n", pairs);
        assertEquals("FALSE", sample(out,"equal")[3]);
        assertEquals("TRUE", sample(out,"above")[3]);
        assertEquals("TRUE", sample(out,"normal")[3]);
        assertEquals("FALSE", sample(out,"unknown")[3]);
        var subtypes = rows(out, "subtype.tsv", "pam50\thrd\ttumors");
        assertTrue(subtypes.contains("LumA\tTRUE\t1"));
        assertTrue(subtypes.contains("LumA\tFALSE\t1"));
        assertFalse(subtypes.stream().anyMatch(r -> r.startsWith("Normal\t") || r.startsWith("NA\t")));
        assertTrue(genes(out).contains("somatic\tBRCA1\tPM\t1"));
    }

    @Test void germlineTakesPrecedenceButBothSourcesRemainVisible() throws IOException {
        String pairs = pair("both");
        events("both","pm",germline(150));
        events("both","snv",snv("chr13", 160, "BRCA2"));
        Path out = run(0, "both\t0.8\tBasal\n", pairs);
        String[] row = sample(out,"both");
        assertArrayEquals(new String[]{"BRCA1","BRCA2","germline"}, Arrays.copyOfRange(row,4,7));
        assertTrue(genes(out).contains("germline\tBRCA1\tPM\t1"));
        assertFalse(genes(out).contains("somatic\tBRCA2\tPM\t1"));
        assertEquals(3, Files.readAllLines(out.resolve("events.tsv")).size());
    }

    @Test void bidelExcludesWholeGeneButLeavesOtherGenesEligible() throws IOException {
        String pairs = pair("deletion");
        events("deletion", "snv", snv("chr17", 120, "BRCA1") + snv("chr13", 130, "BRCA2"));
        events("deletion", "cnv", "chr17\t250\t.\tN\t<DEL>\t.\tPASS\tSYMBOL=BRCA1;GVM=BIDEL;\n");
        Files.writeString(tmp.resolve("deletion/segments.tsv"), SEGMENTS + LOH + "chr17\t201\t300\t1\t1\n");
        Path out = run(0, "deletion\t0.4\tBasal\n", pairs);
        assertEquals("BRCA2", sample(out,"deletion")[5]);
        assertTrue(genes(out).contains("somatic\tBRCA2\tPM\t1"));
        assertFalse(genes(out).contains("somatic\tBRCA1\tPM\t1"));
        assertEquals(4, Files.readAllLines(out.resolve("events.tsv")).size());
    }

    @Test void rejectsUnmatchedOrDuplicateTumorsAndInvalidScores() throws IOException {
        String a = pair("alpha"), b = pair("beta");
        String score = "alpha\t0.4\tLumA\n";
        run(2, score, b);
        run(2, score, a + b);
        run(2, score + "beta\t0.1\tLumB\n", a);
        run(2, score + score, a);
        run(2, score, a + a);
        for (String invalid : List.of("NaN","-0.3","1.1"))
            run(2, "alpha\t" + invalid + "\tLumA\n", a);
    }

    @Test void segmentsSharingOneBaseCannotAssignLohUnambiguously() throws IOException {
        String pairs = pair("overlap");
        events("overlap","snv",snv("chr17", 200, "BRCA1"));
        Files.writeString(tmp.resolve("overlap/segments.tsv"),
                SEGMENTS + "chr17\t100\t200\t1\t0\nchr17\t200\t240\t1\t1\n");
        run(2, "overlap\t0.4\tLumA\n", pairs);
    }

    @Test void missingInputSkipsAndMalformedInputFailsWithoutPartialTables() throws IOException {
        String pairs = pair("first") + pair("last");
        String scores = "first\t0.3\tLumA\nlast\t0.9\tLumB\n";
        events("first","snv",snv("chr17", 122, "BRCA1"));
        run(3, scores, pairs.replace("last/snv.vcf", "last/missing.vcf"));
        events("last","snv","chr17\tinvalid-position\t.\tG\tA\t.\tPASS\tCSQ=A|missense_variant|HIGH|BRCA1;\n");
        run(2, scores, pairs);
    }
}
