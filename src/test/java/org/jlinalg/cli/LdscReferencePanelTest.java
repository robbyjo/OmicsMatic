/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.jlinalg.cli.LdscReferenceCliTest.*;
import static org.junit.jupiter.api.Assertions.*;

class LdscReferencePanelTest {
    @TempDir Path temp;
    private final LdscReferenceCliTest cli = new LdscReferenceCliTest();

    private Path export(Path dir, Map<String,Object> request) throws Exception {
        request.put("export_panel", true);
        var run = cli.run(cli.save(dir, request));
        assertEquals(0, run.code(), run.stderr());
        Path result = dir.resolve("result");
        verifyManifest(result);
        return result;
    }

    private static List<String[]> gzip(Path file) throws Exception {
        try (var input = new GZIPInputStream(Files.newInputStream(file))) {
            return fields(new String(input.readAllBytes(), StandardCharsets.UTF_8));
        }
    }

    @Test void printSelectionNeverLimitsAnnotationsOrFrequencies() throws Exception {
        var m = cli.caseRequest(temp, 2);
        m.put("print_variants", "subset.tsv");
        m.put("print_policy", "source-membership");
        Files.writeString(temp.resolve("subset.tsv"), "variant\nrs7\nrs2\nrs5\nabsent\n");
        Path d = export(temp, m);
        var scores = gzip(d.resolve("reference.l2.ldscore.gz"));
        assertEquals(List.of("SNP","rs5","rs7"), scores.stream().map(a -> a[1]).toList());
        var a = gzip(d.resolve("reference.annot.gz"));
        var f = table(d.resolve("reference.frq"));
        assertArrayEquals(new String[]{"CHR","BP","SNP","CM","A0","A1","A2","A3"}, a.get(0));
        assertEquals(31, a.size());
        assertEquals(30, f.size());
        var audit = table(d.resolve("filter-audit.tsv"));
        int common = 0;
        for (int i = 0; i < 30; i++) {
            String snp = "rs" + (i + 5);
            assertEquals(snp, a.get(i+1)[2]);
            assertEquals(snp, f.get(i)[1]);
            assertEquals(Double.parseDouble(audit.get(i+5)[7]), Double.parseDouble(f.get(i)[3]));
            if (Double.parseDouble(f.get(i)[3]) > .05) common++;
        }
        assertEquals(28, common);
        assertEquals(30, num(NextflowFiles.object(json(d.resolve("model.json")).get("retained_panel")).get("rows")));
    }

    @Test void sparseBimAndSampleSelectionPreserveOriginalCm() throws Exception {
        var m = cli.caseRequest(temp, 1);
        var bim = temp.resolve("reference.bim");
        var rows = fields(Files.readString(bim));
        var text = new StringBuilder();
        for (int i = 0; i < rows.size(); i++) {
            var row = rows.get(i);
            row[0] = "chr1";
            row[2] = Double.toString(i - 10.125);
            text.append("\n").append(String.join("\t", row)).append("\n");
        }
        Files.writeString(bim, text);
        Path d = export(temp, m);
        var a = gzip(d.resolve("reference.annot.gz"));
        var s = gzip(d.resolve("reference.l2.ldscore.gz"));
        var f = table(d.resolve("reference.frq"));
        var audit = table(d.resolve("filter-audit.tsv")).stream().filter(r -> r[2].equals("true")).toList();
        assertEquals(audit.size(), f.size());
        for (int i = 0; i < f.size(); i++) {
            var r = a.get(i+1);
            var src = rows.get(Integer.parseInt(r[2].substring(2)));
            assertEquals(src[2], r[3]);
            assertEquals("1", r[0]);
            assertEquals("1", s.get(i+1)[0]);
            assertArrayEquals(new String[]{"1",audit.get(i)[1],src[3]}, Arrays.copyOf(f.get(i),3));
            assertEquals(Double.parseDouble(audit.get(i)[7]), Double.parseDouble(f.get(i)[3]));
        }
    }

    @Test void continuousColumnsRemainUnroundedAndOrdered() throws Exception {
        var m = cli.caseRequest(temp, 4);
        Path d = export(temp, m);
        var a = gzip(d.resolve("reference.annot.gz"));
        var rows = table(temp.resolve("reference.tsv"));
        int n = 0;
        for (var audit : table(d.resolve("filter-audit.tsv"))) if (audit[2].equals("true")) {
            String[] row = rows.get(Integer.parseInt(audit[0]));
            var out = a.get(++n);
            assertEquals(row[0], out[2]);
            for (int j = 2; j < row.length; j++)
                assertEquals(Double.parseDouble(row[j]), Double.parseDouble(out[j+2]));
        }
        assertEquals(n+1, a.size());
    }

    @Test void complementaryFivePercentFrequenciesPreserveSourceRounding() throws Exception {
        var m = cli.caseRequest(temp, 0);
        m.put("annotations", List.of("base"));
        m.put("annotation_mode", "unpartitioned");
        m.put("sample_table", null);
        m.put("coordinate_units", "bp");
        var fam = Files.readAllLines(temp.resolve("reference.fam"));
        Files.write(temp.resolve("reference.fam"), fam.subList(0,10));
        Files.writeString(temp.resolve("reference.bim"), "1 low 0 12 A G\n1 high 0 34 A G\n");
        Files.write(temp.resolve("reference.bed"), new byte[]{108,27,1,2,0,0,-2,-1,15});
        Files.writeString(temp.resolve("reference.tsv"), "variant\tcoordinate\nlow\t12\nhigh\t34\n");
        var d = export(temp, m);
        assertEquals(List.of("0.05", "5.0000000000000044E-2"),
                table(d.resolve("reference.frq")).stream().map(r -> r[3]).toList());
        assertEquals("1.0", Files.readString(d.resolve("reference.l2.M_5_50")).strip());
        assertEquals("2.0", Files.readString(d.resolve("reference.l2.M")).strip());
        assertEquals("1", gzip(d.resolve("reference.annot.gz")).get(2)[4]);
    }

    @Test void rejectInvalidOptionsHeadersAndLociWithoutAdmittingThePanel() throws Exception {
        for (String problem : List.of("type","header","space","order","autosome")) {
            var d = temp.resolve(problem);
            var m = cli.caseRequest(d, 2);
            m.put("export_panel", problem.equals("type") ? "true" : Boolean.TRUE);
            var ref = d.resolve("reference.tsv");
            var bim = d.resolve("reference.bim");
            if (problem.equals("header") || problem.equals("space")) {
                String label = problem.equals("header") ? "SNP" : "foo bar";
                m.put("annotations", List.of("A0",label,"A2","A3"));
                Files.writeString(ref,Files.readString(ref).replace("A1",label));
            } else if (problem.equals("order"))
                Files.writeString(bim,Files.readString(bim).replace("100060","100001"));
            else if (problem.equals("autosome"))
                Files.writeString(bim,Files.readString(bim).replaceAll("(?m)^1 ", "X "));
            cli.refused(d, cli.run(cli.save(d,m)), 2);
        }
    }

    @Test void existingRequestsRemainScoreOnly() throws Exception {
        for (String mode : List.of("absent","false")) {
            var d = temp.resolve(mode);
            var m = cli.caseRequest(d, 2);
            if (mode.equals("false")) m.put("export_panel", false);
            var run = cli.run(cli.save(d,m));
            assertEquals(0, run.code(), run.stderr());
            verifyManifest(d.resolve("result"));
            assertFalse(Files.exists(d.resolve("result/reference.frq")));
            assertFalse(Files.exists(d.resolve("result/reference.annot.gz")));
        }
    }
}
