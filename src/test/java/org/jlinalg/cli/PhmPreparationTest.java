/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PhmPreparationTest {
    @TempDir Path root;

    Path write(String name, String text) throws Exception {
        return Files.writeString(root.resolve(name), text);
    }

    @Test void expressionUsesEqualGroupBaselineAndCountsUniqueDetectedCells() throws Exception {
        Path m = write("x.mtx", "%%MatrixMarket matrix coordinate real general\n2 3 4\n1 1 1\n1 1 1\n1 2 2\n2 3 8\n");
        Path genes = write("gene-ids","a\nb\n");
        Path groups = write("cells","cell_id\tcell_type\nx\tA\ny\tA\nz\tB\n");
        Path sites = write("sites","feature\tchrom\ttss\na\t1\t100\nb\t1\t200\n");
        Path out = Files.createDirectory(root.resolve("expression"));
        PhmExpression.run(Map.of("matrix",m.toString(),"genes",genes.toString(),"cells",groups.toString(),
                "tss",sites.toString(),"units","log-normalized","min-cells","2"), out, new HashMap<>(), new ArrayList<>());
        try (var t = PhmTables.open(out.resolve("features.tsv"),"A","B","baseline")) {
            var rows = t.getRecords();
            assertEquals(1,rows.size());
            assertEquals("a",rows.get(0).get("feature"));
            assertEquals(2,Double.parseDouble(rows.get(0).get("A")));
            assertEquals(1,Double.parseDouble(rows.get(0).get("baseline")));
        }
    }

    @Test void regionalLdIncludesUnmatchedReferenceAndReportsConstant() throws Exception {
        Path doses = write("panel", "chrom\tpos\tvariant\tA\tB\tC\tD\n1\t100\tx\t0\t0\t2\t2\n1\t101\ty\t2\t2\t0\t0\n1\t104\tmono\t0\t0\t0\t0\n");
        Path tss = write("tss", "feature\tchrom\ttss\ng\t1\t101\n");
        Path ld = Files.createDirectory(root.resolve("ld"));
        var warnings = new ArrayList<String>();
        PhmLdScores.run(Map.of("dosages",doses.toString(),"tss",tss.toString()),ld,new HashMap<>(),warnings);
        try (var table = PhmTables.open(ld.resolve("ld.tsv"), "ld_score")) {
            var rows = table.getRecords();
            assertEquals(3,rows.size());
            assertEquals(2,PhmTables.number(rows.get(0),"ld_score"),1e-12);
            assertEquals(-0.5,PhmTables.number(rows.get(2),"ld_score"));
        }
        assertFalse(warnings.isEmpty());
        Path gwas = write("gwas", "chrom\tpos\tvariant\tbeta\tse\tpeak\n1\t100\ta\t0.4\t0.2\t1\n");
        Path dst = Files.createDirectory(root.resolve("associations"));
        PhmAssociations.run(Map.of("gwas",gwas.toString(),"tss",tss.toString(),"ld",ld.resolve("ld.tsv").toString(),
                "atac-columns","peak","rounding","full"),dst,new HashMap<>(),new ArrayList<>());
        try (var table = PhmTables.open(dst.resolve("associations.tsv"),"log_bf","log_prior","peak")) {
            var rows = table.getRecords(); assertEquals(1,rows.size());
            var r = rows.get(0);
            assertEquals("1",r.get("peak"));
            assertEquals("x",r.get("reference_variant"));
            assertEquals(-Math.log(2)-22.91/500000,PhmTables.number(r,"log_prior"),1e-12);
            assertEquals((Math.log(0.04/0.14)+4*0.10/0.14)/2,PhmTables.number(r,"log_bf"),1e-12);
        }
    }

    @Test void reportedPReconstructionAndMhCBoundaryAreExplicit() throws Exception {
        Path tss = write("genes","feature\tchrom\ttss\nkeep\t6\t28510120\nexclude\t6\t28510121\n");
        Path ld = write("ld","feature\tchrom\tpos\tvariant\tld_score\nkeep\t6\t28510120\trs\t1\nexclude\t6\t28510120\trs\t1\n");
        Path gwas = write("gwas", "chrom\tpos\tvariant\tbeta\tp\n6\t28510120\trs\t0.2\t0.04550026389635842\n");
        Path dst = Files.createDirectory(root.resolve("results"));
        var warn = new ArrayList<String>();
        PhmAssociations.run(Map.of("gwas",gwas.toString(),"tss",tss.toString(),"ld",ld.toString(),"se-from-p","true","rounding","full"),dst,new HashMap<>(),warn);
        try (var table = PhmTables.open(dst.resolve("associations.tsv"),"log_bf")) {
            var rows = table.getRecords(); assertEquals(1,rows.size());
            assertEquals("keep",rows.get(0).get("feature"));
            assertEquals((Math.log(0.01/0.11)+4*0.10/0.11)/2,PhmTables.number(rows.get(0),"log_bf"),1e-12);
        }
        assertTrue(warn.stream().anyMatch(x -> x.contains("reconstructed")));
    }

    @Test void positionJoinPreservesBothReferenceMatchesAndOriginalVariantId() throws Exception {
        Path tss = write("tss","feature\tchrom\ttss\ng\t1\t100\n");
        Path ld = write("regional","feature\tchrom\tpos\tvariant\tld_score\ng\t1\t100\tT-A\t1\ng\t1\t100\tT-G\t1.5\n");
        Path gwas = write("summary","chrom\tpos\tvariant\tbeta\tse\n1\t100\trs1\t0.3\t0.2\n");
        Path dst = Files.createDirectory(root.resolve("joined"));
        PhmAssociations.run(Map.of("gwas",gwas.toString(),"ld",ld.toString(),"tss",tss.toString()),
                dst,new HashMap<>(),new ArrayList<>());
        try (var tab = PhmTables.open(dst.resolve("associations.tsv"),"gwas_variant","reference_variant","variant")) {
            var rows = tab.getRecords();
            assertEquals(2,rows.size());
            assertNotEquals(rows.get(0).get("variant"),rows.get(1).get("variant"));
            assertEquals(List.of("rs1","rs1"),rows.stream().map(r -> r.get("gwas_variant")).toList());
            assertEquals(List.of("T-A","T-G"),rows.stream().map(r -> r.get("reference_variant")).toList());
        }
    }

    @Test void matchesThePublishedAwkPrecisionAtObservedDistanceTies() throws Exception {
        Path tss = write("tss", "feature\tchrom\ttss\na\t1\t100000\n");
        Path gwas = write("summary", "chrom\tpos\tvariant\tbeta\tse\n1\t107775\ta\t0.1\t0.1\n1\t110475\tb\t0.1\t0.1\n1\t149750\tc\t0.1\t0.1\n");
        Path ld = write("ld", "feature\tchrom\tpos\tvariant\tld_score\na\t1\t107775\ta\t1\na\t1\t110475\tb\t1\na\t1\t149750\tc\t1\n");
        Path dst = Files.createDirectory(root.resolve("rounded"));
        PhmAssociations.run(Map.of("gwas",gwas.toString(),"ld",ld.toString(),"tss",tss.toString(),"window","50000"),
                            dst,new HashMap<>(),new ArrayList<>());
        try (var tab = PhmTables.open(dst.resolve("associations.tsv"),"log_prior")) {
            var rows = tab.getRecords();
            assertEquals(List.of(-3.5625,-4.79964,-22.7954),rows.stream().map(r -> Double.valueOf(r.get("log_prior"))).toList());
        }
    }
}
