/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class GwasRapiddCliTest {
    @TempDir Path tmp;

    private static String row(int id, String p, int mantissa, int exponent) {
        return """
            {"association_id":%d,"p_value":%s,"pvalue_mantissa":%d,"pvalue_exponent":%d,
             "snp_allele":[{"rs_id":"rs123","effect_allele":"C"}],
             "reported_trait":["lipids","triglycerides"],"snp_effect_allele":["rs123-C"],
             "_links":{"self":{"href":"https://www.ebi.ac.uk/gwas/rest/api/v2/associations/%d"}}}
            """.formatted(id,p,mantissa,exponent,id);
    }

    private String page(int index, int total, String... rows) throws IOException {
        String url = GwasRapiddPage.endpoint("rs123", index, false);
        boolean more = (index+1)*100 < total;
        String next = more ? ",\"next\":{\"href\":\"" +
                GwasRapiddPage.endpoint("rs123",index+1,false) + "\"}" : "";
        String page = """
            {"_embedded":{"associations":[%s]},"_links":{"self":{"href":"%s"}%s},
             "page":{"size":100,"number":%d,"totalPages":%d,"totalElements":%d}}
            """.formatted(String.join(",", rows), url, next, index, (total+99)/100, total);
        Files.writeString(tmp.resolve("rs123." + index + ".json"), page);
        return page;
    }

    private Path check(String name, int code, String ids, String... extra) throws Exception {
        var input = Files.writeString(tmp.resolve("ids.tsv"), "variant_id\n" + ids);
        Path dir = tmp.resolve(name);
        var args = new ArrayList<>(List.of("lookup", "--input", input.toString(), "--archive", tmp.toString(),
                "--source", name.startsWith("legacy") ? "replay-v1" : "replay-v2", "--out", dir.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        assertEquals(code, GwasRapiddCli.run(args.toArray(String[]::new),stream,stream), log::toString);
        if (code != 0) {
            assertTrue(log.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(dir.resolve("associations.tsv")));
            assertFalse(Files.exists(dir.resolve("pages")));
            assertTrue(Files.isRegularFile(dir.resolve("WARNINGS.md")));
        }
        return dir;
    }

    @Test void exactCutoffAndUnderflow() throws Exception {
        page(0, 3, row(1,"0.0",2,-546), row(2,"5.0E-8",5,-8), row(3,"0.00002",2,-5));
        var dir = check("exact",0,"rs123\n");
        var hits = Files.readAllLines(dir.resolve("hits.tsv"));
        assertEquals(2,hits.size());
        assertTrue(hits.get(1).endsWith("\t2E-546\tTRUE"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("mantissa"));
        var inclusive = check("inclusive",0,"rs123\n","--inclusive","true");
        assertEquals(3,Files.readAllLines(inclusive.resolve("hits.tsv")).size());
        assertEquals(-1, Files.mismatch(tmp.resolve("rs123.0.json"),dir.resolve("pages/rs123.0.json")));
    }

    @Test void zeroHitsAreDistinctFromUnavailableArchive() throws Exception {
        check("missing",3,"rs123\n");
        page(0,0);
        Path dir = check("zero",0,"rs123\n");
        assertEquals("rs123\t0\t0\t0\t1", Files.readAllLines(dir.resolve("leads.tsv")).get(1));
        assertEquals(1,Files.readAllLines(dir.resolve("hits.tsv")).size());
    }

    @Test void rejectBadInputsAndMismatchedAssociations() throws Exception {
        check("duplicate",2,"rs123\nrs123\n");
        check("invalid",2,"rs123&size=200\n");
        page(0,1,row(1,"0",5,-8));
        check("disagree",2,"rs123\n");
        page(0,1,row(1,"3e-10",3,-10).replace("rs123","rs322"));
        check("wrong-id",2,"rs123\n");
        var raw = page(0,1,row(1,"3e-10",3,-10));
        Files.writeString(tmp.resolve("rs123.0.json"),raw.replace("rs_id=rs123","rs_id=rs999"));
        check("mismatch",2,"rs123\n");
        Files.writeString(tmp.resolve("rs123.0.json"),raw + "extra");
        check("malformed",2,"rs123\n");
    }

    @Test void discardPartialDataOnUnexpectedContinuation() throws Exception {
        String[] rows = java.util.stream.IntStream.rangeClosed(1,100)
                .mapToObj(i -> row(i,"3E-10",3,-10)).toArray(String[]::new);
        page(0,101,rows);
        check("missing-page",3,"rs123\n");
        page(1,101,row(2,"3e-10",3,-10));
        check("repeated",2,"rs123\n");
        page(1,102,row(101,"3e-10",3,-10),row(102,"3e-10",3,-10));
        check("changed",2,"rs123\n");
        page(1,101,row(101,"3e-10",3,-10));
        var dir = check("complete",0,"rs123\n");
        assertEquals("rs123\t101\t101\t0\t2",Files.readAllLines(dir.resolve("leads.tsv")).get(1));
    }

    @Test void missingProbabilityPreservesRowWithoutDeclaringHit() throws Exception {
        page(0,1,row(1,"null",3,-10).replace("\"pvalue_mantissa\":3","\"pvalue_mantissa\":null"));
        var dir = check("no-p",0,"rs123\n");
        assertEquals("rs123\t1\t0\t1\t1",Files.readAllLines(dir.resolve("leads.tsv")).get(1));
        assertTrue(Files.readAllLines(dir.resolve("associations.tsv")).get(1).endsWith("\tNA\tNA"));
    }

    @Test void unpaginatedLegacyAssociationAndInteraction() throws Exception {
        var folder = Files.createDirectory(tmp.resolve("rs123"));
        String text = """
            {"_links":{"self":{"href":"https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/rs123/associations"}},
             "_embedded":{"associations":[{"pvalue":4e-9,"pvalueMantissa":4,"pvalueExponent":-9,"snpInteraction":true,
                "_links":{"self":{"href":"https://www.ebi.ac.uk/gwas/rest/api/associations/789"}},
                "loci":[{"strongestRiskAlleles":[{"riskAlleleName":"rs456-G"},{"riskAlleleName":"rs123-A"}]}],
                "lastMappingDate":"2021-03-02T18:11:32.000+0200","range":"[NR]"}]}}
            """;
        var page = Files.writeString(folder.resolve("associations.json"),text);
        var dir = check("legacy",0,"rs123\n");
        String[] fields = Files.readAllLines(dir.resolve("hits.tsv")).get(1).split("\t");
        assertEquals("789",fields[1]);
        assertEquals("TRUE",fields[7]);
        assertEquals("NA",fields[10]);
        assertEquals("2021-03-02 16:11:32",fields[16]);
        assertTrue(fields[22].contains("rs456-G"));
        Files.writeString(page,text.replaceFirst("\"self\"","\"next\":{},\"self\""));
        check("legacy-truncated",2,"rs123\n");
    }
}
