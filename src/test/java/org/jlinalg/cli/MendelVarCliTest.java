/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MendelVarCliTest {
    @TempDir Path root;
    private static final String LOCI = "genome_build\tID\tchrom\tinterval_start\tinterval_end\n";
    private static final String GENES = "genome_build\tannotation_version\tchrom\tgene_start\tgene_end\tstrand\t"
            + "gene_name\talias_symbol\thgnc_id\tEnsembl_gene_id\tdisease_name\thpo\tdo\n";
    private static final String OUTPUT = "ID\tchrom\tinterval_start\tinterval_end\tgene_name\talias_symbol\thgnc_id\t"
            + "Ensembl_gene_id\tgene_start\tgene_end\tstrand\tdisease_name\thpo\tdo\n";
    private static final String ANNOTATION = "GRCh37\tv7\tchr2\t100\t120\t-\tA\t\t1\tENSG1\tthyroid\tHP:1\tDO:1\n";

    Path write(String filename, String text) throws Exception {
        return Files.writeString(root.resolve(filename), text);
    }
    int run(String op, String destination, String... options) {
        var args = new ArrayList<>(List.of(op, "--genome-build", "GRCh37", "--annotation-version", "v7",
                "--out", root.resolve(destination).toString()));
        args.addAll(List.of(options));
        return MendelVarCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void inclusivePointQueriesStrandAsymmetryAndRepeatedEvidenceArePreserved() throws Exception {
        Path loci = write("loci", LOCI + "GRCh37\tend\t2\t130\t130\nGRCh37\toutside\t2\t131\t131\n"
                + "GRCh37\tstart\tchr2\t98\t98\nGRCh37\tleft\t2\t97\t97\nGRCh37\tdifferentChr\t10\t98\t130\n");
        Path genes = write("genes", GENES + ANNOTATION + ANNOTATION
                + "GRCh37\tv7\t2\t99\t125\t+\tNoId\tNA\tNA\tENSG9\tother\t.\t.\n");
        assertEquals(0, run("overlap", "result", "--intervals", loci.toString(), "--annotations", genes.toString(),
                "--gene-upstream", "10", "--gene-downstream", "2"));
        String left = "start\tchr2\t98\t98\tA\tNA\t1\tENSG1\t100\t120\t-\tthyroid\tHP:1\tDO:1\n";
        String right = "end\tchr2\t130\t130\tA\tNA\t1\tENSG1\t100\t120\t-\tthyroid\tHP:1\tDO:1\n";
        assertEquals(OUTPUT + left + left + right + right, Files.readString(root.resolve("result/disease_overlap.txt")));
    }

    @Test void repeatedLocusIdsAreNotCollapsedAndFlanksStopAtBaseOne() throws Exception {
        Path loci = write("loci", LOCI + "GRCh37\tdup\tX\t1\t1\nGRCh37\tdup\tX\t1\t1\n");
        Path genes = write("genes", GENES + "GRCh37\tv7\tchrX\t3\t3\t+\tB\tALT\t2\tENSG2\ttext\t.\t.\n");
        assertEquals(0, run("overlap", "result", "--intervals", loci.toString(), "--annotations", genes.toString(), "--gene-upstream", "15"));
        List<String> rows = Files.readAllLines(root.resolve("result/disease_overlap.txt"));
        assertEquals(3, rows.size());
        assertEquals(rows.get(1), rows.get(2));
        assertTrue(rows.get(1).contains("ENSG2\t3\t3\t+"));
    }

    @Test void invalidMetadataAndNoMatchesHaveNoPartialScienceProducts() throws Exception {
        Path loci = write("loci", LOCI + "GRCh37\tr\t2\t120\t121\n");
        Path wrong = write("wrong", GENES + ANNOTATION + ANNOTATION.replace("GRCh37", "GRCh38"));
        assertEquals(2, run("overlap", "mismatch", "--annotations", wrong.toString(), "--intervals", loci.toString()));
        assertTrue(Files.readString(root.resolve("mismatch/WARNINGS.md")).contains("genome_build"));
        Path version = write("version", GENES + ANNOTATION.replace("v7", "v8"));
        assertEquals(2, run("overlap", "version-mismatch", "--annotations", version.toString(), "--intervals", loci.toString()));
        Path distant = write("distant", GENES + ANNOTATION.replace("chr2", "chr22"));
        assertEquals(2, run("overlap", "no-overlap", "--annotations", distant.toString(), "--intervals", loci.toString()));
        assertFalse(Files.exists(root.resolve("no-overlap/disease_overlap.txt")));
        assertEquals(3, run("overlap", "unavailable", "--annotations", root.resolve("absent").toString(), "--intervals", loci.toString()));
        assertTrue(Files.readString(root.resolve("unavailable/WARNINGS.md")).contains("SKIP3"));
    }

    @Test void reviewMatchesLiteralTermsWithinSelectedFieldsAndPreservesMultilineEvidence() throws Exception {
        String prefix = "R\tchr2\t100\t120\tGENE\tNA\t1\tENSG1\t100\t120\t+\t";
        String matched = prefix + "\"Text [A]\nand a\tthyroid phenotype\"\tTHYROID\t.\n";
        Path in = write("original", OUTPUT + matched + matched + prefix + "irrelevant\t.\tTHYROID\n");
        Path terms = write("terms", "thyroid\nTHYROID\n[A]\n");
        assertEquals(0, run("review", "selected", "--input", in.toString(), "--keywords", terms.toString(), "--fields", "disease_name,hpo"));
        assertEquals(OUTPUT + matched + matched, Files.readString(root.resolve("selected/selected.tsv")));
        var evidence = Files.readAllLines(root.resolve("selected/keyword-matches.tsv"));
        assertEquals(7, evidence.size());
        assertEquals("2\tR\tGENE\thpo\tthyroid", evidence.get(6));
        Path other = write("other", "not in this table\n");
        assertEquals(0, run("review", "empty", "--input", in.toString(), "--keywords", other.toString(), "--fields", "disease_name"));
        assertEquals(OUTPUT, Files.readString(root.resolve("empty/selected.tsv")));
        assertTrue(Files.readString(root.resolve("empty/WARNINGS.md")).contains("No records matched"));
    }
    @Test void versionedOntologiesPreserveIdsNamespacesAlternateIdsAndUnresolvedTokens() throws Exception {
        // Public class names: https://purl.obolibrary.org/obo/HP_0000821 and https://purl.obolibrary.org/obo/DOID_11633
        // Alternate/colliding terms below are synthetic controls for identifier handling.
        Path hp = write("hp.obo", "format-version: 1.2\ndata-version: hpo-fixture\n\n[Term]\nid: HP:0000821\n"
                + "name: Hypothyroidism\ndef: \"Deficiency of thyroid hormone.\" []\nalt_id: HP:9999001\nalt_id: HP:9999002\nalt_id: HP:9999003\n"
                + "\n[Term]\nid: HP:9999002\nname: obsolete unrelated term\nis_obsolete: true\nalt_id: HP:9999003\n");
        Path disease = write("do.obo", "format-version: 1.2\ndata-version: do-fixture\n\n[Term]\nid: DOID:11633\n"
                + "name: thyroid hormone resistance syndrome\n\n[Term]\nid: DOID:0000821\nname: synthetic control\nis_obsolete: true\n");
        String row = "R\tchr2\t100\t100\tA\tNA\t1\tENSG1\t100\t120\t+\tunrelated\t9999001;9999002;9999003;HP:0000821;DOID:11633;NA\t0000821,11633\n";
        Path input = write("example", OUTPUT + row);
        Path terms = write("terms", "thyroid\ncontrol\n");
        assertEquals(0, run("review", "mapped", "--input", input.toString(), "--keywords", terms.toString(), "--fields", "hpo,do",
                "--hpo-obo", hp.toString(), "--do-obo", disease.toString()));
        assertEquals(OUTPUT + row, Files.readString(root.resolve("mapped/selected.tsv")));
        var evidence = Files.readAllLines(root.resolve("mapped/ontology-matches.tsv"));
        assertEquals(7, evidence.size());
        assertTrue(evidence.contains("1\tR\tA\thpo\t9999001\tHP:0000821\talternate\tfalse\tdefinition\tthyroid\tDeficiency of thyroid hormone.\thpo-fixture"));
        assertTrue(evidence.contains("1\tR\tA\tdo\t0000821\tDOID:0000821\tprimary\ttrue\tname\tcontrol\tsynthetic control\tdo-fixture"));
        assertTrue(Files.readString(root.resolve("mapped/ontology-unmapped.tsv")).contains("1\tR\tA\thpo\tDOID:11633\thpo-fixture"));
        assertTrue(Files.readString(root.resolve("mapped/ontology-unmapped.tsv")).contains("9999003\thpo-fixture\tambiguous_alternate"));
        assertFalse(Files.readString(root.resolve("mapped/ontology-matches.tsv")).contains("9999002"));
        assertTrue(Files.readString(root.resolve("mapped/WARNINGS.md")).contains("ontology-unmapped.tsv"));
        assertEquals(1, Files.readAllLines(root.resolve("mapped/keyword-matches.tsv")).size());
        Path unversioned = write("unknown.obo","[Term]\nid: HP:0000821\nname: Hypothyroidism\n");
        assertEquals(2,run("review","unknown","--input",input.toString(),"--fields","hpo","--keywords",terms.toString(),
                "--hpo-obo",unversioned.toString()));
        assertTrue(Files.readString(root.resolve("unknown/WARNINGS.md")).contains("data-version"));
    }
}
