/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LimmaBatchTest {
    @TempDir Path dir;
    private int sequence;
    private static final String HEADER = "feature_id\ta\tb\tc\td\n";
    private static final String BATCH = "sample_id\tbatch\na\tA\nb\tA\nc\tB\nd\tB\n";
    private static final double NA = Double.NaN;

    private Path file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text);
    }

    private void execute(int expected, Path out, Path expression, Object... extra) {
        var args = new ArrayList<>(List.of("remove-batch","--matrix",expression.toString(),"--out",out.toString()));
        for (Object arg : extra) args.add(arg.toString());
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, LimmaWorkflowCli.run(args.toArray(String[]::new),console,console),
                    () -> args + "\n" + log.toString(UTF_8));
        }
        if (expected != 0)
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
    }

    private Path run(int expected, Path expression, Object... extra) {
        Path out = dir.resolve("batch " + ++sequence);
        execute(expected,out,expression,extra);
        for (String name : List.of("adjusted.tsv","coefficients.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(name)), name);
        return out;
    }

    private static void row(Path out, String table, int line, String id, double... expected) throws IOException {
        String text = Files.readAllLines(out.resolve(table + ".tsv")).get(line);
        String[] fields = text.split("\t",-1);
        assertEquals(id,fields[0],text);
        assertEquals(expected.length+1,fields.length,text);
        for (int i=0; i<expected.length; i++) {
            if (Double.isNaN(expected[i])) assertEquals("NA",fields[i+1],text);
            else assertEquals(expected[i],Double.parseDouble(fields[i+1]),1e-10,text);
        }
    }

    @Test void sumContrastsRecenterUnequalBatchesOnMeanOfLevelMeans() throws IOException {
        Path x = file("proteins.tsv",HEADER+"protein1\t2\t4\t9\t15\n");
        Path batch = file("plates.tsv",BATCH.replace("d\tB","d\tC"));
        Path out = run(0,x,"--batch",batch);
        // Level means are 3, 9 and 15. The original two-unit within-plate difference survives.
        assertEquals(HEADER.stripTrailing(),Files.readAllLines(out.resolve("adjusted.tsv")).get(0));
        row(out,"coefficients",1,"protein1",9,-6,0);
        row(out,"adjusted",1,"protein1",8,10,9,9);
    }

    @Test void crossedBatchesAndCenteredCovariatePreserveTreatment() throws IOException {
        StringBuilder matrix = new StringBuilder("feature_id");
        StringBuilder batch = new StringBuilder("sample_id\tbatch\n");
        StringBuilder second = new StringBuilder("sample_id\tbatch2\n");
        StringBuilder cov = new StringBuilder("sample_id\tage\n");
        StringBuilder design = new StringBuilder("sample_id\tIntercept\ttreated\n");
        StringBuilder group = new StringBuilder("sample_id\tgroup\n");
        for (int i=0; i<8; i++) {
            String sample = "S" + i;
            matrix.append('\t').append(sample);
            batch.append(sample).append(i < 4 ? "\tA\n" : "\tB\n");
            second.append(sample).append(i%4 < 2 ? "\tC\n" : "\tD\n");
            cov.append(sample).append(i%4 == 0 || i%4 == 3 ? "\t40\n" : "\t60\n");
            design.append(sample).append("\t1\t").append(i%2).append('\n');
            group.append(sample).append(i%2 == 0 ? "\tcontrol\n" : "\ttreated\n");
        }
        Path x = file("log.tsv",matrix+"\ng\t12\t24\t14\t6\t6\t18\t8\t0\n");
        Path p = file("plate.tsv",batch.toString()), q = file("run.tsv",second.toString());
        Path age = file("age.tsv",cov.toString());
        Path d = run(0,x,"--batch",p,"--batch2",q,"--covariates",age,"--design",file("design",design.toString()));
        Path g = run(0,x,"--batch",p,"--batch2",q,"--covariates",age,"--group",file("group",group.toString()));
        row(d,"coefficients",1,"g",10,2,3,4,.5);
        for (Path out : List.of(d,g)) row(out,"adjusted",1,"g",10,12,10,12,10,12,10,12);
    }

    @Test void suppliedNoInterceptDesignIsUsedLiterally() throws IOException {
        Path x = file("matrix",HEADER+"g\t13\t5\t7\t-1\n");
        Path design = file("design","sample_id\tkeep\na\t1\nb\t0\nc\t1\nd\t0\n");
        Path out = run(0,x,"--design",design,"--batch",file("batch",BATCH));
        row(out,"coefficients",1,"g",10,3);
        row(out,"adjusted",1,"g",10,2,10,2);
    }

    @Test void voomHeadersAndSampleWeightsApplyCorrectionEvenAtExcludedSamples() throws IOException {
        Path x = file("logcpm.tsv","feature\ta\tb\tc\td\ng\t2\t4\t9\t13\n");
        Path weights = file("weights","sample_id\tweight\na\t1\nb\t0\nc\t1\nd\t1\n");
        Path out = run(0,x,"--batch",file("batch",BATCH.replace("sample_id","sample")),"--weights",weights);
        row(out,"coefficients",1,"g",6.5,-4.5);
        row(out,"adjusted",1,"g",6.5,8.5,4.5,8.5);
    }

    @Test void centerCovariatesBeforeOmittingMissingObservations() throws IOException {
        Path x = file("isoforms",HEADER+"r1\t1\t3\t5\tNA\nr2\tNA\t3\t5\t11\n");
        Path cov = file("cov","sample_id\trin\na\t0\nb\t1\nc\t2\nd\t5\n");
        Path out = run(0,x,"--covariates",cov);
        row(out,"coefficients",1,"r1",5,2);
        row(out,"coefficients",2,"r2",5,2);
        row(out,"adjusted",1,"r1",5,5,5,NA);
        row(out,"adjusted",2,"r2",NA,5,5,5);
    }

    @Test void geneWeightsProduceDistinctRanksAndLeaveUnestimableEffectsUnsubtracted() throws IOException {
        Path x = file("matrix",HEADER+"full\t2\t4\t9\t13\none\t2\t4\t9\t13\nnone\t2\t4\t9\t13\n");
        Path weights = file("weights",HEADER+"full\t1\t3\t1\t1\none\t1\t1\tNA\t-2\nnone\t0\t0\t0\t0\n");
        Path out = run(0,x,"--batch",file("batch",BATCH),"--weights",weights);
        row(out,"coefficients",1,"full",7.25,-3.75);
        row(out,"adjusted",1,"full",5.75,7.75,5.25,9.25);
        row(out,"coefficients",2,"one",3,NA);
        row(out,"coefficients",3,"none",NA,NA);
        row(out,"adjusted",2,"one",2,4,9,13);
        row(out,"adjusted",3,"none",2,4,9,13);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void retainedEffectWinsWhenBatchIsConfounded() throws IOException {
        Path x = file("matrix",HEADER+"r\t2\t4\t9\t13\n");
        Path design = file("design","sample_id\tintercept\tgroupA\na\t1\t1\nb\t1\t1\nc\t1\t0\nd\t1\t0\n");
        Path out = run(0,x,"--design",design,"--batch",file("batch",BATCH));
        row(out,"coefficients",1,"r",11,-8,NA);
        row(out,"adjusted",1,"r",2,4,9,13);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void rejectsAmbiguousOrMisalignedMetadataAndWeights() throws IOException {
        Path x = file("matrix",HEADER+"p\t1\t2\t3\t4\nq\t4\t3\t2\t1\n");
        Path batch = file("batch",BATCH);
        run(2,x);
        run(2,x,"--batch",file("constant",BATCH.replace("\tB\n","\tA\n")));
        run(2,x,"--batch",file("reordered",BATCH.replace("a\tA\nb\tA","b\tA\na\tA")));
        run(2,x,"--batch",file("duplicate",BATCH.replace("d\tB","c\tB")));
        run(2,x,"--batch",batch,"--group",file("group",BATCH.replace("batch","group")),
                "--design",file("design","sample_id\tx\na\t1\nb\t1\nc\t1\nd\t1\n"));
        run(2,x,"--batch",batch,"--weights",file("reversed",HEADER+"q\t1\t1\t1\t1\np\t1\t1\t1\t1\n"));
        run(2,x,"--batch",batch,"--weights",file("short",HEADER+"p\t1\t1\t1\t1\n"));
        run(2,x,"--batch",batch,"--weights",file("sample-order","sample_id\tweight\nb\t1\na\t1\nc\t1\nd\t1\n"));
        run(2,x,"--covariates",file("missing","sample_id\tx\na\tNA\nb\t2\nc\t3\nd\t4\n"));
    }

    @Test void invalidRowsCannotLeavePartialTables() throws IOException {
        Path batch = file("batch",BATCH);
        for (String suffix : List.of("p\t1\t2\t3\t4\n","q\t1\t2\t3\n","q\t1\t2\t3\toops\n"))
            run(2,file("bad",HEADER+"p\t1\t2\t3\t4\n"+suffix),"--batch",batch);
        run(2,file("duplicate-sample",HEADER.replace("\td","\tc")+"p\t1\t2\t3\t4\n"),"--batch",batch);
    }

    @Test void absentPrerequisitesSkipAndExistingResultsStayIntact() throws IOException {
        Path x = file("matrix",HEADER+"x\t1\t2\t3\t4\n"), batch = file("batch",BATCH);
        run(3,x,"--batch",dir.resolve("absent"));
        run(3,dir.resolve("absent"),"--batch",batch);
        Path out = run(0,x,"--batch",batch);
        byte[] data = Files.readAllBytes(out.resolve("adjusted.tsv"));
        execute(2,out,x,"--batch",batch);
        assertArrayEquals(data,Files.readAllBytes(out.resolve("adjusted.tsv")));
    }
}
