package org.jlinalg.cli;

import java.nio.file.*;
import java.sql.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PredictDbCliTest {
    @TempDir Path dir;

    private void database(String name,String countName,String records) throws Exception {
        try (var c=DriverManager.getConnection("jdbc:sqlite:"+dir.resolve(name));var q=c.createStatement()) {
            q.execute("CREATE TABLE extra(gene TEXT,["+countName+"] INTEGER,[pred.perf.R2] REAL,[pred.perf.pval] REAL,[pred.perf.qval] REAL)");
            q.execute("INSERT INTO extra VALUES "+records);
        }
    }
    @Test void fdrUsesAllTestedCellTypesBeforeThresholdsAndSeparatesAncestries() throws Exception {
        database("one.db","n_snps_in_model","('a',2,0.01,0.02,0.07),('b',0,0.8,0.05,0.05)");
        database("two.db","n.snps.in.model","('a',1,0.4,0.9,0.04),('c',3,0.7,NULL,NULL)");
        database("three.db","n_snps_in_model","('a',3,0.01,0.05,0.05)");
        Path list=dir.resolve("inputs.tsv");
        Files.writeString(list,"ancestry\tmodel\tdatabase\nEUR\tfirst\tone.db\nEUR\tsecond\ttwo.db\nAFR\tfirst\tthree.db\n");
        for (String mode : List.of("within-ancestry","deposited")) {
            Path result=dir.resolve(mode);
            assertEquals(0,PredictDbCli.run(new String[]{"--method","imputability","--fdr",mode,"--models",list.toString(),
                    "--out",result.toString()},System.out,System.err));
            List<String> models=Files.readAllLines(result.resolve("results/models.tsv"));
            assertTrue(models.get(1).endsWith(mode.equals("within-ancestry") ? "\t0.06\texcluded" : "\t0.07\texcluded"));
            assertTrue(models.get(3).endsWith(mode.equals("within-ancestry") ? "\t0.9\texcluded" : "\t0.04\tselected"));
            assertTrue(models.get(4).endsWith("\tNA\tunassessable"));
            assertTrue(models.get(5).endsWith("\t0.05\tselected"));
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("1 model row."));
        }
    }
    @Test void missingTrainingRuntimeIsSkippedBeforeAnyResultIsPublished() throws Exception {
        Path input=dir.resolve("input.tsv");Files.writeString(input,"header\n");
        Path out=dir.resolve("training");
        String p=input.toString();
        assertEquals(3,PredictDbCli.run(new String[]{"--method","train-v7","--genes",p,"--variants",p,
                "--expression",p,"--genotypes",p,"--covariates",p,"--chromosome","18","--seed","123",
                "--training-script",dir.resolve("missing.R").toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIPPED"));
        assertFalse(Files.exists(out.resolve("results")));
    }
}
